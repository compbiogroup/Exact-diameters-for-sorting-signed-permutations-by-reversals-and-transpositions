"""Check size-twelve orbit sizes and cycle signatures by literal matching transforms."""
from collections import Counter
import csv
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "rounds/12/src"))
from audit import all_images, structural_signature

all_words = set()
classes = Counter()
states = Counter()
orbit_sizes = Counter()
for line in (HERE / "catalogo12_completo.tsv").read_text().splitlines():
    _, tag, *values = line.split()
    word = tuple(map(int, values))
    signature = tuple(map(int, tag.split("-")))
    assert len(word) == 12 and {abs(x) for x in word} == set(range(1,13))
    orbit = all_images(word)
    assert word in orbit and not (orbit & all_words)
    assert all(structural_signature(p) == signature for p in orbit)
    all_words.update(orbit)
    classes[tag] += 1
    states[tag] += len(orbit)
    orbit_sizes[len(orbit)] += 1
assert len(all_words) == 69199 and sum(classes.values()) == 1420
assert orbit_sizes == {13:3, 26:174, 52:1243}
with (HERE / "catalogo12_censo.csv").open(newline="") as handle:
    reference = list(csv.DictReader(handle))
assert len(reference) == 20
assert all(classes[r["assinatura"]] == int(r["classes"])
           and states[r["assinatura"]] == int(r["permutacoes"]) for r in reference)
for tag in sorted(classes):
    print(tag, classes[tag], states[tag])
print("Total", sum(classes.values()), len(all_words))
