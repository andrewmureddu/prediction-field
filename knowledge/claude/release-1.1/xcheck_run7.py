import sys, hashlib
# Cross-check MANIFEST.sha256 carried-forward lines against the build hash lists and registered prediction hashes.
man = {}
for ln in open('MANIFEST.sha256', encoding='utf-8'):
    if ln.startswith('#') or not ln.strip():
        continue
    h, p = ln.rstrip('\n').split('  ', 1)
    man[p] = h
print('manifest entries:', len(man))
fk = {}
for ln in open('SHA256-F-K.txt'):
    h, p = ln.strip().split('  ', 1); fk[p] = h
lq = {}
for ln in open('SHA256-L-Q.txt'):
    h, p = ln.strip().split('  ', 1); lq[p] = h
ok = bad = 0
for p, h in lq.items():
    if man.get(p) == h: ok += 1
    else: bad += 1; print('L-Q MISMATCH', p)
for base, h in fk.items():
    hits = [p for p in man if p.rsplit('/', 1)[-1] == base]
    if len(hits) == 1 and man[hits[0]] == h: ok += 1
    else: bad += 1; print('F-K MISMATCH', base, hits)
print('build-list cross-check: %d equal, %d differ (of %d)' % (ok, bad, len(fk) + len(lq)))
reg = {  # full registered hashes from RESEARCH-AGENDA.md registration notes / MANIFEST-PLAN.md
 'f':'e91de22bb4047dd5a413da99ead1cabee434751ad77ba6ca9b7263cc4fe10234',
 'g':'4a5757475e6eaef9bf2db17086ffe5a1d67e8d09d935b2c9222fd5759993ec4b',
 'h':'bbbcb71e72c6017398404fa502fbc1a6e2ce0ee89daf8ae776a9cfdcd4fb2f2e',
 'i':'476f4fb8768dcce5912765e59973385d0411454a4301297e123ff6d67f20f371',
 'j':'07c68975351ff9f97ff03031874c71fc26bb02693e0371e72897bc5560a10571',
 'k':'536fe7b82a23faad363f44443d9a37da4574a67426285d7c1cddfb13cdd6212e',
 'l':'37fc11734cad519f37a20dc73033d84e28da5b6ff427664010726ffaf3b033ec',
 'm':'b5093c4a475892262d796922619001604c226257cf8e748eb189330660928e50',
 'n':'cbb4b9ee059e612566a1ab604600e8ef6dd05dffe4e1b4ab5b579e3a10b5040e',
 'o':'8673762777f2701fd568c04e27976cf6763f07c0b866c2f6b5b332f16557dc0e',
 'p':'c3918494a41eb3fe49a97445519566a2f22a4763c2e136ae6f6dbf187f1aaa2a',
 'q':'6eb5fb778e47966cf90330ff94417f1f0e961163fd41e1a9d2b1258a145e4623'}
pk = sum(man.get('predictions/predictions_gauss_%s.md' % b) == h for b, h in reg.items())
print('prediction lines equal to registered hashes: %d of %d' % (pk, len(reg)))
rd = hashlib.sha256(open('README.md', 'rb').read()).hexdigest()
print('README.md local sha256:', rd, 'manifest line equal:', man['README.md'] == rd)
# carried-forward lines vs the 28 Nov manifest: only README.md may differ
old = {}
for ln in open('MANIFEST.28nov.sha256', encoding='utf-8'):
    if ln.startswith('#') or not ln.strip(): continue
    h, p = ln.rstrip('\n').split('  ', 1); old[p] = h
diff = [p for p in set(old) | set(man) if old.get(p) != man.get(p)]
print('entries differing from the 28 Nov manifest:', sorted(diff))
