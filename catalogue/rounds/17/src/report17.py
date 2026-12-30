"""Typeset the audited counts in the Round 17 note."""

import json
from pathlib import Path
import sys


def n(value):
    return f"{value:,}".replace(",", r"\,")


def signature(label):
    return r"\((" + ",".join(label.split("-")) + r")\)"


def rows(values):
    return "\n".join(" & ".join(value) + r" \\" for value in values)


def macros(record):
    cat = record["catalogue"]
    dense = record["dense12"]
    results = record["decisions"]
    pilot = record["pilot15"]
    values = []
    for label, counts in sorted(cat["by_signature"].items(), key=lambda item: tuple(map(int, item[0].split("-")))):
        if counts["classes"]:
            values.append((signature(label), n(counts["classes"]), n(counts["words"]), str(counts["round"])))
    decision_rows = []
    for label in ("2-3-3-5", "2-3-4-4", "3-3-3-4"):
        counts = results[f"complete12_{label}"]
        generated = record["reverse"][label]["generated"]
        if label == "2-3-3-5":
            generated += record["reverse"]["reversal"]["generated"]
        decision_rows.append((signature(label), n(generated), n(sum(counts["positive"].values())),
                              n(sum(counts["exact"].values())), n(counts["exact"].get("excluded", 0))))
    p = results["pilot15"]
    pilot_rows = [
        ("Emparelhamentos após filtros locais", pilot["tested"]),
        ("Ocorrências realizáveis", pilot["connected"]),
        ("Ocorrências certificadas por prefixos curtos", pilot["connected"] - pilot["unresolved"]),
        ("Classes residuais distintas no piloto", sum(p["positive"].values())),
        ("Certificadas por busca de prefixos", p["positive"]["found"]),
        ("Certificadas pela busca exata", p["exact"]["found"]),
    ]
    return {"CatalogWords": n(cat["words"]), "CatalogClasses": n(cat["classes"]),
            "CatalogueRows": rows(values), "DenseLayouts": n(dense["supports"]),
            "DenseTested": n(dense["tested"]), "DenseConnected": n(dense["connected"]),
            "DecisionRows": rows(decision_rows), "PilotRows": rows((label, n(value)) for label, value in pilot_rows)}


if __name__ == "__main__":
    record = json.loads(Path(sys.argv[1]).read_text())
    commands = ["\\newcommand{\\" + key + "}{" + value + "}" for key, value in macros(record).items()]
    Path(sys.argv[2]).write_text("\n".join(commands) + "\n")
