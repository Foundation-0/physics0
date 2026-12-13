"""Run all mathematical, native, mutation and record tests in this interpreter."""

import sys
import unittest
from pathlib import Path

if __name__ == "__main__":
    root = Path(__file__).resolve().parent
    suite = unittest.defaultTestLoader.discover(str(root))
    result = unittest.TestResult()
    suite.run(result)
    for test, error in result.errors + result.failures:
        print(test, error, file=sys.stderr)
    if not result.wasSuccessful() or result.skipped or not result.testsRun:
        raise SystemExit("verification failed or incomplete")
    print(f"{result.testsRun} tests passed, 0 skipped")
