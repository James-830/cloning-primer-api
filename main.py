"""
main.py - 專門給 Capafy / Dify 等 Agent 平台呼叫的生物資訊 API
"""

from fastapi import FastAPI, HTTPException
from fastapi.middleware.cors import CORSMiddleware
from pydantic import BaseModel, Field
import Bio.Restriction as Restriction
from Bio.Seq import Seq
import primer3

app = FastAPI(
    title="Cloning Primer Agent API",
    description="提供基因與載體分析、限制酶挑選及 Primer 設計功能的 API",
    version="1.0.0"
)

# 允許跨域請求 (Capafy 呼叫時必需)
app.add_middleware(
    CORSMiddleware,
    allow_origins=["*"],
    allow_credentials=True,
    allow_methods=["*"],
    allow_headers=["*"],
)

# --- 輸入格式定義 ---
class PrimerRequest(BaseModel):
    gene_sequence: str = Field(..., description="Target Gene 的 DNA 序列 (5' -> 3')")
    vector_mcs_sequence: str = Field(..., description="Vector MCS 區域的 DNA 序列 (5' -> 3')")
    cloning_strategy: str = Field(
        default="Sticky + Blunt",
        description="選殖策略: 'Double Sticky', 'Sticky + Blunt', 或 'Double Blunt'"
    )
    protective_bases: str = Field(default="ATC", description="5' 端保護鹼基，預設 3bp (ATC)")
    frame_shift_fwd: str = Field(default="", description="Forward 讀碼框校正 Base")
    frame_shift_rev: str = Field(default="", description="Reverse 讀碼框校正 Base")

TARGET_TM_IDEAL = 60.0
TARGET_TM_MIN = 58.0
TARGET_TM_MAX = 62.0

def get_enzyme_type(enzyme_name: str) -> str:
    try:
        enz = getattr(Restriction, enzyme_name)
        return "Blunt" if enz.is_blunt() else "Sticky"
    except:
        return "Unknown"

def calculate_core_annealing(gene_seq: str, is_forward: bool = True):
    seq_str = gene_seq.upper().strip()
    if not is_forward:
        seq_str = str(Seq(seq_str).reverse_complement())
        
    best_seq, best_tm, best_diff = "", 0.0, 999.0

    for length in range(18, 31):
        candidate = seq_str[:length]
        tm = primer3.calc_tm(candidate)
        diff = abs(tm - TARGET_TM_IDEAL)
        if diff < best_diff:
            best_diff, best_seq, best_tm = diff, candidate, tm
        if TARGET_TM_MIN <= tm <= TARGET_TM_MAX:
            break
            
    return best_seq, round(best_tm, 2)

def check_secondary_structure(primer_seq: str) -> list[str]:
    hp = primer3.calc_hairpin(primer_seq)
    sd = primer3.calc_homodimer(primer_seq)
    warnings = []
    if hp.structure_found and hp.dsg < -9000:
        warnings.append(f"強 Hairpin 結構 (ΔG = {hp.dsg/1000:.1f} kcal/mol)")
    if sd.structure_found and sd.dsg < -9000:
        warnings.append(f"強 Self-Dimer 結構 (ΔG = {sd.dsg/1000:.1f} kcal/mol)")
    return warnings

@app.get("/")
def health_check():
    return {"status": "ok", "message": "Cloning Primer Design API 正常運作中！"}

@app.post("/design-primers")
def design_primers(req: PrimerRequest):
    clean_gene = "".join(req.gene_sequence.split()).upper()
    clean_mcs = "".join(req.vector_mcs_sequence.split()).upper()

    if not clean_gene or not clean_mcs:
        raise HTTPException(status_code=400, detail="請提供完整的 Gene 與 Vector MCS 序列。")

    # 1. 搜尋限制酶
    all_enz = Restriction.AllEnzymes
    vec_analysis = Restriction.Analysis(all_enz, Seq(clean_mcs))
    single_cutters = vec_analysis.unique_cutters()
    gene_analysis = Restriction.Analysis(all_enz, Seq(clean_gene))
    
    usable = [str(enz) for enz in single_cutters if len(gene_analysis.search(enz)) == 0]

    if not usable:
        raise HTTPException(status_code=400, detail="在 Vector MCS 上找不到可用且不切斷 Target Gene 的限制酶！")

    sticky_enzs = [e for e in usable if get_enzyme_type(e) == "Sticky"]
    blunt_enzs = [e for e in usable if get_enzyme_type(e) == "Blunt"]

    # 2. 依策略挑選限制酶
    fwd_enz = usable[0]
    rev_enz = usable[1] if len(usable) > 1 else usable[0]

    if req.cloning_strategy == "Double Sticky" and len(sticky_enzs) >= 2:
        fwd_enz, rev_enz = sticky_enzs[0], sticky_enzs[1]
    elif req.cloning_strategy == "Sticky + Blunt" and sticky_enzs and blunt_enzs:
        fwd_enz, rev_enz = sticky_enzs[0], blunt_enzs[0]
    elif req.cloning_strategy == "Double Blunt" and len(blunt_enzs) >= 2:
        fwd_enz, rev_enz = blunt_enzs[0], blunt_enzs[1]

    # 3. 設計 Primers
    fwd_core, fwd_core_tm = calculate_core_annealing(clean_gene, is_forward=True)
    fwd_site = str(getattr(Restriction, fwd_enz).site)
    full_fwd = (req.protective_bases + fwd_site + req.frame_shift_fwd + fwd_core).upper()
    full_fwd_tm = round(primer3.calc_tm(full_fwd), 2)
    fwd_warns = check_secondary_structure(full_fwd)

    rev_core, rev_core_tm = calculate_core_annealing(clean_gene, is_forward=False)
    rev_site = str(getattr(Restriction, rev_enz).site)
    full_rev = (req.protective_bases + rev_site + req.frame_shift_rev + rev_core).upper()
    full_rev_tm = round(primer3.calc_tm(full_rev), 2)
    rev_warns = check_secondary_structure(full_rev)

    return {
        "status": "success",
        "strategy_used": req.cloning_strategy,
        "usable_enzymes_count": len(usable),
        "usable_enzymes_list": usable,
        "forward_primer": {
            "full_sequence": full_fwd,
            "core_annealing_seq": fwd_core,
            "enzyme_used": fwd_enz,
            "enzyme_type": get_enzyme_type(fwd_enz),
            "core_tm_pcr": fwd_core_tm,
            "full_tm": full_fwd_tm,
            "length_bp": len(full_fwd),
            "warnings": fwd_warns
        },
        "reverse_primer": {
            "full_sequence": full_rev,
            "core_annealing_seq": rev_core,
            "enzyme_used": rev_enz,
            "enzyme_type": get_enzyme_type(rev_enz),
            "core_tm_pcr": rev_core_tm,
            "full_tm": full_rev_tm,
            "length_bp": len(full_rev),
            "warnings": rev_warns
        }
    }
