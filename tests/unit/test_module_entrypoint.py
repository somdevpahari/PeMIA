import runpy
import unittest
from unittest.mock import patch


class TestModuleEntrypoint(unittest.TestCase):
    def test_python_m_propagates_cli_return_code(self):
        with patch("pemia.cli.main", return_value=7):
            with self.assertRaises(SystemExit) as caught:
                runpy.run_module("pemia.__main__", run_name="__main__")
        self.assertEqual(caught.exception.code, 7)


if __name__ == "__main__":
    unittest.main()
