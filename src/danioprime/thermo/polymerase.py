"""Polymerase-aware primer Tm/Ta calculation and fin-clip PCR master-mix recipes.

Implements the SantaLucia (1998) unified nearest-neighbor enthalpy/entropy
model paired with Owczarzy et al. (2004) monovalent salt correction (for Taq,
OneTaq, Q5, and KAPA2G) and Schildkraut & Lifson (1965) salt correction (for
Phusion HF), reproducing NEB Tm Calculator annealing guidance across common
zebrafish genotyping and high-fidelity cloning polymerases.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any

from .nn import duplex_enthalpy_entropy

_R_CAL = 1.987  # Gas constant in cal / (mol * K)


@dataclass(frozen=True)
class PolymeraseProfile:
    """Buffer salt, annealing rule, and thermal cycling spec for a PCR enzyme."""

    key: str
    name: str
    short_name: str
    buffer_salt_mm: float
    primer_conc_nm: float
    tm_method: str  # "owczarzy" | "schildkraut"
    ta_rule: str    # "offset" | "phusion"
    ta_offset: float
    ta_cap: float
    init_denat_c: int
    init_denat_s: int
    denat_c: int
    denat_s: int
    anneal_s: int
    ext_c: int
    ext_s_per_kb: int
    ext_min_s: int
    final_ext_s: int
    master_mix_label: str
    notes: str

    def to_dict(self) -> dict[str, Any]:
        return {
            "key": self.key,
            "name": self.name,
            "short_name": self.short_name,
            "buffer_salt_mm": self.buffer_salt_mm,
            "primer_conc_nm": self.primer_conc_nm,
            "tm_method": self.tm_method,
            "ta_rule": self.ta_rule,
            "ta_offset": self.ta_offset,
            "ta_cap": self.ta_cap,
            "init_denat_c": self.init_denat_c,
            "init_denat_s": self.init_denat_s,
            "denat_c": self.denat_c,
            "denat_s": self.denat_s,
            "anneal_s": self.anneal_s,
            "ext_c": self.ext_c,
            "ext_s_per_kb": self.ext_s_per_kb,
            "ext_min_s": self.ext_min_s,
            "final_ext_s": self.final_ext_s,
            "master_mix_label": self.master_mix_label,
            "notes": self.notes,
        }


POLYMERASE_PROFILES: dict[str, PolymeraseProfile] = {
    "taq": PolymeraseProfile(
        key="taq",
        name="Standard Taq / GoTaq / DreamTaq (2× Master Mix)",
        short_name="Taq / GoTaq",
        buffer_salt_mm=51.0,
        primer_conc_nm=200.0,
        tm_method="owczarzy",
        ta_rule="offset",
        ta_offset=-5.0,
        ta_cap=68.0,
        init_denat_c=95,
        init_denat_s=120,
        denat_c=95,
        denat_s=20,
        anneal_s=20,
        ext_c=72,
        ext_s_per_kb=60,
        ext_min_s=30,
        final_ext_s=300,
        master_mix_label="2× GoTaq / Taq Master Mix",
        notes="Routine HotSHOT fin-clip genotyping & CRISPR-STAT; leaves 3'-A overhangs.",
    ),
    "q5": PolymeraseProfile(
        key="q5",
        name="NEB Q5 High-Fidelity (2× Master Mix)",
        short_name="NEB Q5",
        buffer_salt_mm=150.0,
        primer_conc_nm=500.0,
        tm_method="owczarzy",
        ta_rule="offset",
        ta_offset=1.0,
        ta_cap=72.0,
        init_denat_c=98,
        init_denat_s=30,
        denat_c=98,
        denat_s=10,
        anneal_s=20,
        ext_c=72,
        ext_s_per_kb=25,
        ext_min_s=20,
        final_ext_s=120,
        master_mix_label="2× Q5 High-Fidelity Master Mix",
        notes="Runs ~6–8 °C hotter than Taq (high-salt Q5 buffer); ideal for Sanger/NGS & cloning.",
    ),
    "phusion": PolymeraseProfile(
        key="phusion",
        name="Phusion High-Fidelity (HF 2× Master Mix)",
        short_name="Phusion HF",
        buffer_salt_mm=222.0,
        primer_conc_nm=500.0,
        tm_method="schildkraut",
        ta_rule="phusion",
        ta_offset=3.0,
        ta_cap=72.0,
        init_denat_c=98,
        init_denat_s=30,
        denat_c=98,
        denat_s=10,
        anneal_s=20,
        ext_c=72,
        ext_s_per_kb=20,
        ext_min_s=15,
        final_ext_s=300,
        master_mix_label="2× Phusion HF Master Mix",
        notes="Uses Schildkraut-Lifson high-salt Tm; add 3% DMSO for GC-rich zebrafish exons.",
    ),
    "onetaq": PolymeraseProfile(
        key="onetaq",
        name="NEB OneTaq (2× Standard Master Mix)",
        short_name="NEB OneTaq",
        buffer_salt_mm=51.0,
        primer_conc_nm=200.0,
        tm_method="owczarzy",
        ta_rule="offset",
        ta_offset=-5.0,
        ta_cap=68.0,
        init_denat_c=94,
        init_denat_s=30,
        denat_c=94,
        denat_s=20,
        anneal_s=20,
        ext_c=68,
        ext_s_per_kb=60,
        ext_min_s=30,
        final_ext_s=300,
        master_mix_label="2× OneTaq Standard Master Mix",
        notes="68 °C extension handles AT-rich zebrafish introns cleanly; reliable on crude lysates.",
    ),
    "kapa": PolymeraseProfile(
        key="kapa",
        name="KAPA2G Fast HotStart Genotyping Mix",
        short_name="KAPA2G Fast",
        buffer_salt_mm=50.0,
        primer_conc_nm=500.0,
        tm_method="owczarzy",
        ta_rule="offset",
        ta_offset=-3.0,
        ta_cap=68.0,
        init_denat_c=95,
        init_denat_s=180,
        denat_c=95,
        denat_s=15,
        anneal_s=15,
        ext_c=72,
        ext_s_per_kb=15,
        ext_min_s=10,
        final_ext_s=60,
        master_mix_label="2× KAPA2G Fast Genotyping Mix",
        notes="Fast 35-cycle zebrafish fin-clip screening (~45 min total run time).",
    ),
}


def get_polymerase(key: str = "taq") -> PolymeraseProfile:
    norm = (key or "taq").strip().lower().replace("-", "_").replace(" ", "_")
    if norm not in POLYMERASE_PROFILES:
        raise ValueError(
            f"unknown polymerase {key!r}; choose from {', '.join(POLYMERASE_PROFILES)}"
        )
    return POLYMERASE_PROFILES[norm]


def list_polymerases() -> list[dict[str, Any]]:
    return [p.to_dict() for p in POLYMERASE_PROFILES.values()]


def _nn_raw_1m(seq: str, conc_nm: float) -> float:
    """SantaLucia (1998) 1 M NaCl reference Tm in degrees Celsius."""
    clean = "".join(c for c in seq.upper() if c in "ACGT")
    if len(clean) < 2:
        raise ValueError("primer sequence must contain at least 2 DNA bases")
    dh, ds = duplex_enthalpy_entropy(clean)
    conc_m = conc_nm * 1e-9
    return (dh * 1000.0) / (ds + _R_CAL * math.log(conc_m)) - 273.15


def _owczarzy_2004(tm_raw: float, seq: str, salt_mm: float) -> float:
    clean = "".join(c for c in seq.upper() if c in "ACGT")
    fgc = (clean.count("G") + clean.count("C")) / len(clean)
    ln_s = math.log(salt_mm / 1000.0)
    corr = (4.29e-5 * fgc - 3.95e-5) * ln_s + 9.40e-6 * (ln_s ** 2)
    return 1.0 / (1.0 / (tm_raw + 273.15) + corr) - 273.15


def _schildkraut_lifson(tm_raw: float, salt_mm: float) -> float:
    return tm_raw + 16.6 * math.log10(salt_mm / 1000.0)


def polymerase_tm(seq: str, polymerase: str = "taq") -> float:
    """Return buffer-adjusted primer Tm (degC) for the chosen polymerase."""
    prof = get_polymerase(polymerase)
    if prof.tm_method == "schildkraut":
        raw = _nn_raw_1m(seq, prof.primer_conc_nm / 4.0)
        return round(_schildkraut_lifson(raw, prof.buffer_salt_mm), 1)
    raw = _nn_raw_1m(seq, prof.primer_conc_nm)
    return round(_owczarzy_2004(raw, seq, prof.buffer_salt_mm), 1)


def polymerase_ta(
    fwd_seq: str,
    rev_seq: str,
    polymerase: str = "taq",
    *,
    dmso_pct: float = 0.0,
) -> dict[str, Any]:
    """Return recommended annealing temperature (Ta) and per-primer Tm values."""
    prof = get_polymerase(polymerase)
    tm_f = polymerase_tm(fwd_seq, prof.key)
    tm_r = polymerase_tm(rev_seq, prof.key)
    min_tm = min(tm_f, tm_r)
    if prof.ta_rule == "phusion":
        ta_val = 0.93 * min_tm + 7.5
    else:
        ta_val = min_tm + prof.ta_offset
    ta_val = min(ta_val, prof.ta_cap)
    ta_val -= 0.6 * max(0.0, float(dmso_pct))
    ta_val = max(48.0, round(ta_val, 1))
    return {
        "polymerase": prof.key,
        "polymerase_name": prof.short_name,
        "tm_forward": tm_f,
        "tm_reverse": tm_r,
        "ta": ta_val,
        "delta_tm": round(abs(tm_f - tm_r), 1),
    }


def pcr_cycling_profile(
    product_bp: int,
    fwd_seq: str,
    rev_seq: str,
    *,
    polymerase: str = "taq",
    cycles: int = 35,
    dmso_pct: float = 0.0,
) -> dict[str, Any]:
    """Build a complete polymerase-calibrated PCR thermal cycling protocol."""
    prof = get_polymerase(polymerase)
    ta_info = polymerase_ta(fwd_seq, rev_seq, prof.key, dmso_pct=dmso_pct)
    ext_s = max(prof.ext_min_s, math.ceil((max(100, int(product_bp)) / 1000.0) * prof.ext_s_per_kb))
    return {
        **ta_info,
        "cycles": cycles,
        "extension_s": ext_s,
        "steps": [
            {"stage": "Initial denaturation", "temp_c": prof.init_denat_c, "time_s": prof.init_denat_s, "cycles": 1},
            {"stage": "Denaturation", "temp_c": prof.denat_c, "time_s": prof.denat_s, "cycles": cycles},
            {"stage": "Annealing", "temp_c": ta_info["ta"], "time_s": prof.anneal_s, "cycles": cycles},
            {"stage": "Extension", "temp_c": prof.ext_c, "time_s": ext_s, "cycles": cycles},
            {"stage": "Final extension", "temp_c": prof.ext_c, "time_s": prof.final_ext_s, "cycles": 1},
            {"stage": "Hold", "temp_c": 4, "time_s": 0, "cycles": 1},
        ],
    }


def master_mix_recipe(
    *,
    n_reactions: int = 24,
    reaction_ul: float = 20.0,
    overage_pct: float = 10.0,
    polymerase: str = "taq",
    primer_stock_um: float = 10.0,
    primer_final_um: float = 0.5,
    template_ul: float = 1.0,
    fluorescent_m13: bool = False,
) -> dict[str, Any]:
    """Calculate per-reaction and scaled master-mix pipetting volumes (uL).

    Supports standard 2-primer genotyping as well as 3-primer M13-FAM
    CRISPR-STAT reactions (Varshney et al. 2015: 1:4 F-M13 : M13-FAM ratio).
    """
    prof = get_polymerase(polymerase)
    n = max(1, int(n_reactions))
    rxn = max(5.0, float(reaction_ul))
    mult = n * (1.0 + max(0.0, float(overage_pct)) / 100.0)
    mm_per = round(rxn * 0.5, 2)
    tpl_per = min(round(float(template_ul), 2), rxn * 0.25)

    rows: list[dict[str, Any]] = [
        {
            "component": prof.master_mix_label,
            "per_rxn_ul": mm_per,
            "total_ul": round(mm_per * mult, 1),
        }
    ]
    used = mm_per + tpl_per

    if fluorescent_m13:
        # CRISPR-STAT 3-primer stoichiometry: 0.1 uM M13-F, 0.4 uM R, 0.4 uM FAM-M13
        f_per = round(rxn * (0.1 / primer_stock_um), 2)
        r_per = round(rxn * (0.4 / primer_stock_um), 2)
        fam_per = round(rxn * (0.4 / primer_stock_um), 2)
        rows.extend([
            {"component": f"Forward M13-tailed primer ({primer_stock_um:g} µM)", "per_rxn_ul": f_per, "total_ul": round(f_per * mult, 1)},
            {"component": f"Reverse PIG-tailed primer ({primer_stock_um:g} µM)", "per_rxn_ul": r_per, "total_ul": round(r_per * mult, 1)},
            {"component": f"Universal 6-FAM M13 primer ({primer_stock_um:g} µM)", "per_rxn_ul": fam_per, "total_ul": round(fam_per * mult, 1)},
        ])
        used += f_per + r_per + fam_per
    else:
        p_per = round(rxn * (primer_final_um / primer_stock_um), 2)
        rows.extend([
            {"component": f"Forward primer ({primer_stock_um:g} µM → {primer_final_um:g} µM)", "per_rxn_ul": p_per, "total_ul": round(p_per * mult, 1)},
            {"component": f"Reverse primer ({primer_stock_um:g} µM → {primer_final_um:g} µM)", "per_rxn_ul": p_per, "total_ul": round(p_per * mult, 1)},
        ])
        used += 2.0 * p_per

    water_per = round(max(0.0, rxn - used), 2)
    rows.append({"component": "Nuclease-free H₂O", "per_rxn_ul": water_per, "total_ul": round(water_per * mult, 1)})
    aliquot_per = round(rxn - tpl_per, 2)
    rows.append({"component": "Master mix aliquot / well", "per_rxn_ul": aliquot_per, "total_ul": round(aliquot_per * mult, 1), "is_subtotal": True})
    rows.append({"component": "+ Fin-clip HotSHOT DNA lysate (add per well)", "per_rxn_ul": tpl_per, "total_ul": round(tpl_per * n, 1), "is_template": True})

    return {
        "polymerase": prof.key,
        "polymerase_name": prof.name,
        "n_reactions": n,
        "effective_reactions": round(mult, 2),
        "reaction_ul": rxn,
        "overage_pct": overage_pct,
        "rows": rows,
        "hotshot_note": "HotSHOT fin-clip lysis: 50 µL 50 mM NaOH @ 95 °C for 20 min, cool, neutralize with 5 µL 1 M Tris-HCl pH 8.0; use 1–2 µL supernatant.",
    }
