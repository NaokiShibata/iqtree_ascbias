import unittest
from pathlib import Path
import tempfile

from iqtree_ascbias import (
    is_iqtree_invariant,
    possible_bases,
    read_phylip,
    remove_invariant_sites,
)


class IqtreeInvariantSiteTests(unittest.TestCase):
    def test_iqtree_invariant_site_examples(self) -> None:
        cases = [
            ("AAA", True),
            ("G-N", True),
            ("CY-", True),
            ("GS-G", True),
            ("ARA", True),
            ("ARG", False),
            ("RY?", False),
            ("BDH", True),
            ("BDHV", False),
            ("N?-", True),
        ]

        for pattern, expected in cases:
            with self.subTest(pattern=pattern):
                self.assertIs(is_iqtree_invariant(list(pattern)), expected)

    def test_iqtree2_unknown_characters_are_missing(self) -> None:
        for char in "NX.~!O?-":
            with self.subTest(char=char):
                self.assertEqual(possible_bases(char), frozenset())

    def test_new_missing_chars_in_site_context(self) -> None:
        """New missing-state characters must be handled through is_iqtree_invariant.

        Missing chars (., ~, !, O) map to frozenset() which is filtered out,
        so "A.A" → observed=[frozenset('A'), frozenset('A')] → common={A} → True.
        """
        self.assertIs(is_iqtree_invariant(list("A.A")), True)
        self.assertIs(is_iqtree_invariant(list("A~G")), False)  # A ∩ G → empty → False
        self.assertIs(is_iqtree_invariant(list("A!G")), False)
        self.assertIs(is_iqtree_invariant(list("AOG")), False)
        # All-missing column: no observed, returns True (invariant)
        self.assertIs(is_iqtree_invariant(list("..")), True)
        self.assertIs(is_iqtree_invariant(list("~!")), True)
        self.assertIs(is_iqtree_invariant(list("O?")), True)
        self.assertIs(is_iqtree_invariant(list(".-")), True)

    def test_empty_column_is_invariant(self) -> None:
        """Empty column has no observed states → invariant."""
        self.assertIs(is_iqtree_invariant([]), True)

    def test_remove_invariant_sites_empty_input(self) -> None:
        """Empty input must raise ValueError, not IndexError."""
        with self.assertRaises(ValueError) as ctx:
            remove_invariant_sites([], [])
        self.assertIn("empty alignment", str(ctx.exception))

    def test_remove_invariant_sites_empty_sequences(self) -> None:
        """Sequences list exists but first sequence is empty."""
        with self.assertRaises(ValueError) as ctx:
            remove_invariant_sites(["taxon1"], [""])
        self.assertIn("empty alignment", str(ctx.exception))

    def test_read_phylip_multi_token_sequence(self) -> None:
        """Multi-token sequence data is correctly joined (PHYLIP sequential format).

        In sequential PHYLIP, a line like "A AAAA A" means name="A",
        sequence="AAAAA" (tokens after the name are concatenated).
        This is a valid record and must NOT be rejected.
        """
        content = (
            "2 5\n"
            "A AAAA A\n"
            "taxon2     TTTTT\n"
        )
        with tempfile.NamedTemporaryFile(mode="w", suffix=".phy", delete=False) as f:
            f.write(content)
            path = Path(f.name)
        try:
            names, sequences = read_phylip(path)
            self.assertEqual(names, ["A", "taxon2"])
            self.assertEqual(sequences, ["AAAAA", "TTTTT"])
        finally:
            path.unlink()


if __name__ == "__main__":
    unittest.main()
