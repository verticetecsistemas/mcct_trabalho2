import unittest
from pathlib import Path

from plot_resultados import parse_filename


class FilenameTests(unittest.TestCase):
    def test_wave_number_text_is_preserved(self) -> None:
        for value in ("1", "1.5", "-1.5", "1e-05", "1.0000000000000002"):
            with self.subTest(value=value):
                result = parse_filename(Path(f"p1_n20_k{value}_solucao.csv"))
                self.assertEqual(result, ("p1", 20, value))

    def test_invalid_wave_number_is_rejected(self) -> None:
        for value in ("nan", "inf", "not-a-number"):
            with self.subTest(value=value), self.assertRaises(ValueError):
                parse_filename(Path(f"p1_n20_k{value}_solucao.csv"))


if __name__ == "__main__":
    unittest.main()
