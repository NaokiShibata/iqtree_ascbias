import unittest

from iqtree_ascbias import is_iqtree_invariant, possible_bases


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


if __name__ == "__main__":
    unittest.main()
