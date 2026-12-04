"""Refine inner winning-region moments at the same sampling and parent nodes."""
import hashlib
import json
from pathlib import Path

import check_tail_precision as precision

def main():
    precision.REFINEMENTS = {"inner10": (11, 9, 10)}
    precision.COMPARISONS = {"inner": (("inner", "inner10"),)}
    base_signatures = precision.signatures
    def inner_signatures():
        main_signature, _, hashes = base_signatures()
        source = Path(__file__)
        hashes[source.name] = hashlib.sha256(source.read_bytes()).hexdigest()
        extension = hashlib.sha256(json.dumps(hashes, sort_keys=True).encode()).hexdigest()[:16]
        return main_signature, extension, hashes
    precision.signatures = inner_signatures
    precision.main()

if __name__ == "__main__":
    main()
