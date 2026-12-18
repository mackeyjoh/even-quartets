"""Run two arithmetic checks on the same rebuilt census."""
from pathlib import Path
import json

import audit_sharp
import bookprice
import faces_sharp
import verify


def run():
    root = Path(__file__).resolve().parent
    primary = bookprice.verify

    def check_all(directory):
        primary(directory)
        audit_sharp.run(directory, bookprice)
        observed = json.loads((directory / 'audit_receipt.json').read_text())
        expected = json.loads((directory / 'expected_independent.json').read_text())
        assert observed == expected

    bookprice.verify = check_all
    verify.run()
    faces_sharp.audit(root)


if __name__ == '__main__':
    run()
