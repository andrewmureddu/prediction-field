"""Release 1.1 build helper (Claude, 25 Nov 2026).
Check that prediction files written back from the Projects tool's inline text are byte-identical
to the frozen originals, by comparing SHA-256 against the registered hash (full or prefix).
Usage: python3 verify_roundtrip.py <dir>   (files named predictions_gauss_<x>.md)"""
import hashlib, sys, pathlib

REGISTERED = {  # agenda registration table; full where recorded, else first 16 hex digits
    "f": "e91de22bb4047dd5",
    "g": "4a5757475e6eaef9",
    "h": "bbbcb71e72c60173",
    "i": "476f4fb8768dcce5912765e59973385d0411454a4301297e123ff6d67f20f371",
    "j": "07c68975351ff9f97ff03031874c71fc26bb02693e0371e72897bc5560a10571",
    "k": "536fe7b82a23faad363f44443d9a37da4574a67426285d7c1cddfb13cdd6212e",
    "l": "37fc11734cad519f37a20dc73033d84e28da5b6ff427664010726ffaf3b033ec",
    "m": "b5093c4a475892262d796922619001604c226257cf8e748eb189330660928e50",
    "n": "cbb4b9ee059e612566a1ab604600e8ef6dd05dffe4e1b4ab5b579e3a10b5040e",
    "o": "8673762777f2701fd568c04e27976cf6763f07c0b866c2f6b5b332f16557dc0e",
    "p": "c3918494a41eb3fe49a97445519566a2f22a4763c2e136ae6f6dbf187f1aaa2a",
    "q": "6eb5fb778e47966cf90330ff94417f1f0e961163fd41e1a9d2b1258a145e4623",
}

d = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else ".")
for b, reg in REGISTERED.items():
    p = d / f"predictions_gauss_{b}.md"
    if not p.exists():
        print(f"{b.upper()}: not present"); continue
    h = hashlib.sha256(p.read_bytes()).hexdigest()
    ok = h.startswith(reg)
    print(f"{b.upper()}: {h}  {'MATCH' if ok else 'MISMATCH'} (registered {reg[:16]}{'…' if len(reg) > 16 else ''})")
