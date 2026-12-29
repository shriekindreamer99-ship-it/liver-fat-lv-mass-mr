"""Align the LVMI associations (GCST90244710) to the 116 model B variants, without reselection."""
from pathlib import Path
import numpy as np
import pandas as pd

DATA = Path(__file__).resolve().parent / "data"
LVMI = DATA / "lvmi"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read_csv(path):
    return pd.read_csv(path, sep="\t" if path.suffix == ".tsv" else ",",
                       encoding="utf-8-sig", float_precision="round_trip")


def align_build(base, raw, build):
    """Use rsID *and* coordinate, require an exact or swapped allele pair."""
    key = "variant_id"
    require(raw[key].is_unique and not raw.duplicated(["chromosome", "base_pair_location"]).any(),
            f"GRCh{build}: duplicate variants or positions")
    require(set(raw[key]) == set(base.rsid), f"GRCh{build}: unexpected variant set")
    g = raw.set_index(key).loc[base.rsid].reset_index()
    require((g.chromosome == base.chr).all() and
            (g.base_pair_location == base[f"bp{build}"]).all(),
            f"GRCh{build}: wrong chromosome or position")
    if "rsid" in g:
        require((g.rsid == base.rsid).all(), "Harmonised rsID mismatch")
    same = (g.effect_allele == base.EA) & (g.other_allele == base.OA)
    flip = (g.effect_allele == base.OA) & (g.other_allele == base.EA)
    require((same ^ flip).all(), f"GRCh{build}: allele mismatch")
    require(np.isfinite(g[["beta", "standard_error", "effect_allele_frequency"]]).all().all()
            and (g.standard_error > 0).all(), f"GRCh{build}: invalid beta, SE or EAF")
    f = g.effect_allele_frequency.where(same, 1 - g.effect_allele_frequency)
    pal = (base.EA + base.OA).isin(["AT", "TA", "CG", "GC"])
    gap = (f - base.eaf_pdff).abs()
    require(f.between(0, 1).all() and base.eaf_pdff.between(0, 1).all()
            and (gap <= 0.05).all(), f"GRCh{build}: EAF out of range or discordant")
    require(not (pal & (((f - .5).abs() < .08) | ((base.eaf_pdff - .5).abs() < .08))).any(),
            f"GRCh{build}: ambiguous palindrome")
    return pd.DataFrame(dict(rsid=base.rsid, b_lvmi=g.beta.where(same, -g.beta),
                             s_lvmi=g.standard_error, eaf_lvmi=f, abs_gap=gap,
                             swapped=flip.astype(int), palindromic=pal.astype(int),
                             raw_ea=g.effect_allele, raw_oa=g.other_allele,
                             raw_eaf=g.effect_allele_frequency, raw_beta=g.beta))


def build_input(primary):
    d = primary.copy().reset_index(drop=True)
    require(d.rsid.is_unique and len(d) == 116 and d.source.value_counts().to_dict()
            == {"BMI": 108, "liver": 8}, "Unexpected primary instrument set")
    source = read_csv(DATA / "PDFF_unadjusted.tsv")
    source["rsid"] = source.rsid.replace({"rs12016871": "rs9581854"})
    pdff = source.set_index("rsid", verify_integrity=True).loc[d.rsid].reset_index()
    require((pdff.chromosome == d.chr).all() and (pdff.effect_allele == d.EA).all()
            and (pdff.other_allele == d.OA).all(), "Primary PDFF allele or chromosome mismatch")
    np.testing.assert_allclose(pdff[["beta", "standard_error"]], d[["bx", "sx"]], rtol=0, atol=1e-14)
    d["bp38"] = pdff.base_pair_location
    d["eaf_pdff"] = pdff.effect_allele_frequency
    raw = align_build(d, read_csv(LVMI / "LVMI37.tsv"), 37)
    check = align_build(d, read_csv(LVMI / "LVMI38.tsv"), 38)
    for col in ["b_lvmi", "s_lvmi", "eaf_lvmi"]:
        np.testing.assert_allclose(raw[col], check[col], rtol=0, atol=1e-12, err_msg=col)
    d[["b_lvmi", "s_lvmi"]] = raw[["b_lvmi", "s_lvmi"]]
    qc = pd.DataFrame(dict(rsID=d.rsid, Chr=d.chr, GRCh37=d.bp37, GRCh38=d.bp38,
                           EA=d.EA, OA=d.OA, swapped37=raw.swapped, swapped38=check.swapped,
                           palindrome=raw.palindromic, EAF_gap=raw.abs_gap,
                           LVMI_beta37=raw.b_lvmi, LVMI_beta38=check.b_lvmi,
                           LVMI_SE37=raw.s_lvmi, LVMI_SE38=check.s_lvmi,
                           LVMI_EAF37=raw.eaf_lvmi, LVMI_EAF38=check.eaf_lvmi))
    print(f"LVMI aligned {len(qc)} variants, 37/38 swaps {qc.swapped37.sum()}/"
          f"{qc.swapped38.sum()}, palindromes {qc.palindrome.sum()}, max EAF gap {qc.EAF_gap.max():.6g}")
    return d, raw, qc


def make_s6(d, raw, q_lvm, q_lvmi):
    """Build Data S6. Both Q columns are outputs only."""
    return pd.DataFrame(dict(
        rsID=d.rsid, Chr=d.chr, Position_GRCh37=d.bp37, Position_GRCh38=d.bp38,
        EA=d.EA, OA=d.OA, Instrument_source=d.source.replace({"liver": "PDFF"}),
        EAF_PDFF=d.eaf_pdff, Beta_PDFF_SD=d.bx, SE_PDFF_SD=d.sx,
        Beta_BMI_SD=d.bm, SE_BMI_SD=d.sm, Beta_LVM_g=d.b_lvm, SE_LVM_g=d.s_lvm,
        EAF_LVMI=raw.eaf_lvmi, Beta_LVMI_g_m2=d.b_lvmi, SE_LVMI_g_m2=d.s_lvmi,
        Original_EA_GRCh37=raw.raw_ea, Original_OA_GRCh37=raw.raw_oa,
        Original_EAF_GRCh37=raw.raw_eaf, Original_Beta_LVMI_g_m2_GRCh37=raw.raw_beta,
        Alleles_swapped_GRCh37=raw.swapped, Abs_EAF_difference=raw.abs_gap,
        LVM_Q_contribution=q_lvm, LVMI_Q_contribution=q_lvmi))
