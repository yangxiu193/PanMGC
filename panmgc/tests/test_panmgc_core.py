import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from panmgc.core import (
    classify_member_hit,
    denoise_locus_families,
    norm_chr_key,
    summarize_locus_state,
)


class TestPanMGCCore(unittest.TestCase):
    def test_norm_chr_key(self):
        self.assertEqual(norm_chr_key("BGV006865_ch01"), "1")
        self.assertEqual(norm_chr_key("BGV006865_ch00"), "0")
        self.assertEqual(norm_chr_key("chr12"), "12")
        self.assertEqual(norm_chr_key("chr1H"), "1h")
        self.assertEqual(norm_chr_key("05"), "5")

    def test_frequency_denoising_prevents_union_inflation(self):
        # 20 assemblies carry core pathway {F1, F2, F3, F4}; 5 assemblies each have a unique chimeric artefact
        clusters = []
        for i in range(20):
            fams = {"F1", "F2", "F3", "F4"}
            if i < 5:
                fams.add(f"NOISE_{i}")
            clusters.append({"asm": f"ASM_{i:02d}", "F": fams})
        canon, union = denoise_locus_families(clusters, canon_frac=0.25, min_bio=3)
        self.assertEqual(len(union), 9)
        self.assertEqual(canon, {"F1", "F2", "F3", "F4"})

    def test_relocated_vs_absent_and_lof(self):
        # Absent in window, but 95% identical full-length copy on another chromosome -> relocated
        far_hits = [{"chr": "chr5", "s": 100, "e": 900, "id": 0.95, "cov": 0.92, "fs": 0, "stop": 0}]
        st, *_ = classify_member_hit([], far_hits)
        self.assertEqual(st, "relocated")
        # Absent everywhere -> absent
        st2, *_ = classify_member_hit([], [])
        self.assertEqual(st2, "absent")
        # Clean in-frame premature stop at >=95% identity -> lof_stop
        win_hit = [{"chr": "chr1", "s": 100, "e": 900, "id": 0.98, "cov": 0.99, "fs": 0, "stop": 1}]
        st3, *_ = classify_member_hit(win_hit, win_hit)
        self.assertEqual(st3, "lof_stop")
        # Splice-artefact frameshift without stop -> lof_fs, treated as intact in locus summary
        fs_hit = [{"chr": "chr1", "s": 100, "e": 900, "id": 0.97, "cov": 0.96, "fs": 1, "stop": 0}]
        st4, *_ = classify_member_hit(fs_hit, fs_hit)
        self.assertEqual(st4, "lof_fs")
        loc_st, cis = summarize_locus_state(["intact", "lof_fs", "intact"], 8, 9)
        self.assertEqual(loc_st, "intact")
        self.assertEqual(cis, 1.0)

    def test_flank_gap_guard(self):
        # All members absent, both flanks placed -> true absent (CIS = 0.0)
        self.assertEqual(summarize_locus_state(["absent", "absent", "absent"], 5, 6), ("absent", 0.0))
        # All members absent, one flank missing (assembly break/gap) -> unresolved (not false absent!)
        self.assertEqual(summarize_locus_state(["absent", "absent", "absent"], 5, 1), ("unresolved", None))
        # Partial cluster -> CIS = 0.75
        self.assertEqual(summarize_locus_state(["intact", "intact", "intact", "absent"], 6, 7), ("partial", 0.75))


if __name__ == "__main__":
    unittest.main()
