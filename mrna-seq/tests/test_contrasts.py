import unittest

from all_rnaseq.modules.contrasts import build_contrast_vector


class ContrastVectorTests(unittest.TestCase):
    def test_builds_treatment_effect_vector(self) -> None:
        coeff_names = [
            "Intercept",
            "genotype[T.Y537S]",
            "treatment[T.shPR]",
            "genotype[T.Y537S]:treatment[T.shPR]",
        ]

        vector = build_contrast_vector(
            coeff_names,
            [("treatment[T.shPR]", 1.0)],
        )

        self.assertEqual(vector.tolist(), [0.0, 0.0, 1.0, 0.0])

    def test_builds_interaction_vector(self) -> None:
        coeff_names = [
            "Intercept",
            "genotype[T.Y537S]",
            "treatment[T.shPR]",
            "genotype[T.Y537S]:treatment[T.shPR]",
        ]

        vector = build_contrast_vector(
            coeff_names,
            [("genotype[T.Y537S]:treatment[T.shPR]", 1.0)],
        )

        self.assertEqual(vector.tolist(), [0.0, 0.0, 0.0, 1.0])


if __name__ == "__main__":
    unittest.main()
