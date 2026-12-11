"""Core algorithms for PanMGC: chromosome normalization, within-locus frequency denoising,
synteny-anchored miniprot genotyping, self-alignment splice baseline, and CIS calculation."""
import collections
import math
import re

ANCHOR_ID = 0.80
ANCHOR_MIN = 3
PAD = 300_000
COV_INTACT = 0.80
COV_PRESENT = 0.30
ID_PRESENT = 0.50


def norm_chr_key(seqid: str):
    """Extract canonical chromosome token (e.g. 'BGV006865_ch01' -> '1', 'chr05' -> '5', 'chr1H' -> '1h')."""
    m = re.search(r"(?:^|[_\-.])(?:chr|chromosome|ch)0*([0-9]+[A-Za-z]?|[IVX]+)$", seqid, re.I)
    if m:
        return m.group(1).lower()
    if re.fullmatch(r"0*[0-9]+[A-Za-z]?", seqid):
        return re.sub(r"^0+(?=[0-9])", "", seqid).lower()
    return None


def denoise_locus_families(cluster_list, canon_frac: float = 0.25, min_bio: int = 3, rep_fams=None):
    """Filter union enzyme families at a syntenic locus by within-locus assembly support (>=canon_frac),
    preventing pan-member inflation from singleton annotation chimeras at 100+ genome scale."""
    allf = set().union(*(c["F"] for c in cluster_list))
    n_asms = len({c["asm"] for c in cluster_list})
    min_sup = max(1, int(math.ceil(canon_frac * n_asms)))
    fam_cnt = {x: len({c["asm"] for c in cluster_list if x in c["F"]}) for x in allf}
    canon = {x for x, cnt in fam_cnt.items() if cnt >= min_sup}
    if len(canon) < min_bio:
        if rep_fams is not None and len(rep_fams) >= min_bio:
            canon = set(rep_fams)
        else:
            ranked = sorted(allf, key=lambda x: (-fam_cnt[x], x))
            canon = set(ranked[: min(min_bio, len(ranked))])
    return canon, allf


def classify_member_hit(in_window_hits, all_hits, is_masked_pseudo: bool = False):
    """Classify one biosynthetic query protein in a target genome window into:
    intact | lof_stop | lof_fs | truncated | relocated | absent."""
    valid_win = [h for h in in_window_hits if h["id"] >= ID_PRESENT and h["cov"] >= COV_PRESENT]
    if valid_win:
        h = max(valid_win, key=lambda x: (x["cov"] * x["id"]))
        cn = sum(1 for x in valid_win if x["cov"] >= COV_INTACT)
        stop = h["stop"] if not is_masked_pseudo else 0
        if h["cov"] < COV_INTACT:
            st = "truncated"
        elif stop and not h["fs"] and h["id"] >= 0.95:
            st = "lof_stop"
        elif h["fs"] or stop:
            st = "lof_fs"
        else:
            st = "intact"
        return st, h["id"], h["cov"], cn, f"{h['s']}-{h['e']}"
    far = [h for h in all_hits if h["id"] >= 0.90 and h["cov"] >= COV_INTACT]
    return ("relocated" if far else "absent"), 0.0, 0.0, 0, "0-0"


def summarize_locus_state(member_states, anchors_left_placed: int, anchors_right_placed: int, anchor_min: int = ANCHOR_MIN):
    """Apply self-corrected member states + bilateral syntenic flank placement to call locus state and CIS."""
    norm = [
        "intact" if s == "lof_fs" else ("lof" if s == "lof_stop" else s)
        for s in member_states
    ]
    n = collections.Counter(norm)
    tot = max(len(norm), 1)
    n_abs = n["absent"] + n["relocated"]
    flanks_ok = anchors_left_placed >= anchor_min and anchors_right_placed >= anchor_min
    one_flank = anchors_left_placed >= anchor_min or anchors_right_placed >= anchor_min
    if n_abs == len(norm):
        return ("absent", 0.0) if flanks_ok else ("unresolved", None)
    if not one_flank:
        return ("unresolved", None)
    cis = n["intact"] / tot
    if n["intact"] == len(norm):
        return ("intact", 1.0)
    if n_abs == 0 and n["truncated"] == 0:
        return ("lof", cis)
    return ("partial", cis)
