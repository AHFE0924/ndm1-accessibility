"""Shared constants: NDM-1 sequence, the 15 clinical variants, known mutation positions."""

NDM1 = (
    "MELPNIMHPVAKLSTALAAALMLSGCMPGEIRPTIGQQMETGDQRFGDLVFRQLAPNVWQ"
    "HTSYLDMPGFGAVASNGLIVRDGGRVLVVDTAWTDDQTAQILNWIKQEINLPVALAVVTH"
    "AHQDKMGGMDALHAAGIATYANALSNQLAPQEGMVAAQHSLTFAANGWVEPATAPNFGPL"
    "KVFYPGPGHTSDNITVGIDGTDIAFGGCLIKDSKAKSLGNLGDADTEHYAASARAFGAAF"
    "PKASMIVMSHSAPDSRAAITHTARMADKLR"
)
assert len(NDM1) == 270

AAS = list("ACDEFGHIKLMNPQRSTVWY")

# Exactly as defined in the original repo (AHFE0924/NDMGNN, jupnb NDM_VARIANTS).
NDM_VARIANTS = {
    "NDM-1": [],
    "NDM-2": ["P28A"],
    "NDM-3": ["D95N"],
    "NDM-4": ["M154L"],
    "NDM-5": ["V88L", "M154L"],
    "NDM-6": ["A233V"],
    "NDM-7": ["D130N", "M154L"],
    "NDM-9": ["E152K"],
    "NDM-10": ["A74T", "M154L"],
    "NDM-12": ["G222D", "M154L"],
    "NDM-13": ["D95N", "M154L"],
    "NDM-14": ["D130G"],
    "NDM-15": ["A74T", "V88L", "M154L"],
    "NDM-16": ["A74T", "G222S", "M154L"],
    "NDM-17": ["V88L", "E152K"],
}

# Zinc-binding active site, 1-indexed precursor numbering (PDB 3SPU).
ACTIVE_SITE_1IDX = [120, 122, 124, 189, 208, 250]


def apply_mut(seq, mut):
    wt, pos, new = mut[0], int(mut[1:-1]), mut[-1]
    assert seq[pos - 1] == wt, f"{mut}: expected {wt} at {pos}, found {seq[pos - 1]}"
    return seq[: pos - 1] + new + seq[pos:]


def variant_sequences():
    out = {}
    for name, muts in NDM_VARIANTS.items():
        s = NDM1
        for m in muts:
            s = apply_mut(s, m)
        out[name] = s
    return out


def known_mutations():
    """Every distinct substitution appearing in a clinical NDM variant."""
    s = set()
    for muts in NDM_VARIANTS.values():
        s.update(muts)
    return sorted(s, key=lambda m: (int(m[1:-1]), m))


def known_positions_1idx():
    return sorted({int(m[1:-1]) for m in known_mutations()})


if __name__ == "__main__":
    vs = variant_sequences()
    print(f"{len(vs)} variant sequences, all length {set(len(v) for v in vs.values())}")
    print("distinct clinical substitutions:", known_mutations())
    print("distinct mutated positions (1-idx):", known_positions_1idx())
    diff = [i + 1 for i in range(270) if len({v[i] for v in vs.values()}) > 1]
    print("positions that differ across the variant set:", diff)
