"""Render numerical results into the LaTeX input used by the technical note."""

import json
from pathlib import Path
import sys


def n(value):
    return r"\(" + f"{value:,}".replace(",", r"\,") + r"\)"


def s(signature):
    return r"\((" + signature.replace("-", ",") + r")\)"


def table_rows(rows):
    return "\n".join(" & ".join(line) + r" \\" for line in rows)


def generated(summary, family):
    return sum(row["generated"] for row in summary["size15"][family]["sources"].values())


def macros(summary):
    families = {
        "2-3-11": ("2-11","3-10"),
        "2-4-10": ("3-10","4-9"),
        "2-5-9": ("4-9","5-8"),
        "2-6-8": ("5-8","6-7"),
        "2-7-7": ("6-7",),
    }
    pairs = ("3-10","4-9","5-8","6-7")
    dense, cat = summary["dense"], summary["catalogues12"]
    decisions = summary["decisions"]
    size15 = summary["size15"]
    complete = "2-14" in size15
    excluded = {family: decisions[f"exact15_{family}"].get("excluded",0) for family in size15}
    diameter_eleven = any(excluded.values())
    upper_five = all(not excluded[family] for family in families)
    main = (r"Uma testemunha de \textbf{distância 11} determina \(D(15)=11\)."
            if diameter_eleven else
            r"\textbf{Toda permutação com pelo menos um 2-ciclo em tamanho 15 tem distância no máximo 10.} "
            r"As seis assinaturas restantes foram decididas."
            if complete else
            r"\textbf{As cinco assinaturas restantes com três ciclos e um 2-ciclo em tamanho 15 têm distância no máximo 10.} "
            r"A assinatura \((2,14)\) foi reduzida a um núcleo em tamanho 11.")
    catalogue = ("O censo de tamanho 12 dá " + ", ".join(
        f"{n(cat[x]['classes'])} classes de distância 9 para {s(x)}" for x in pairs) + ".")
    pair_table = [
        ["Classes de suportes", *(n(dense[x]["layouts"]) for x in pairs)],
        ["Ocorrências no complemento", *(n(dense[x]["connected"]) for x in pairs)],
        ["Classes após a triagem inicial", *(n(dense[x]["merged"]) for x in pairs)],
        ["Enviadas à busca exata", *(n(sum(decisions[f"dense_{x}_exact"].values())) for x in pairs)],
        ["Distância 9 no complemento", *(n(decisions[f"dense_{x}_exact"].get("excluded",0)) for x in pairs)],
        ["Distância 9 no catálogo completo", *(n(cat[x]["classes"]) for x in pairs)],
    ]
    five_table = [[s(family), ", ".join(map(s,deps)), n(generated(summary,family)), n(size15[family]["distinct"])]
                  for family,deps in families.items()]
    from9 = summary["single"]["single11_from9"]
    first_negative = decisions["single11_from9_lift12_exact"].get("excluded",0)
    outcome = ("Todas receberam cota 8." if not first_negative else
               f"A busca esgotou o horizonte oito para {n(first_negative)} classes.")
    stage = (
        r"Num núcleo \((12)\) de distância 8, uma transposição que cria duas adjacências deixa um 10-ciclo de distância 7 em tamanho 9. "
        f"A geração a partir dessas sementes tem {n(from9['domain']['generated'])} ocorrências. "
        f"Após a triagem, retivemos um superconjunto de {n(from9['merged']['distinct'])} classes que cobre "
        r"todos os possíveis núcleos de distância 8 desse ramo. "
        f"A expansão de uma adjacência e a reversão inversa deram {n(from9['lifts']['generated'])} ocorrências de tamanho 12. "
        f"A busca exata recebeu {n(sum(decisions['single11_from9_lift12_exact'].values()))} classes. "
        + outcome
    )
    if complete:
        second = summary["single"]["single11_dense"]
        stage += r"""

No complemento, reduzimos a ordem dos cortes por rotação e reflexão
dos rótulos e por inversão do sentido de percurso do ciclo. Enumeramos
todas as atribuições de sinais que impedem duas criações. """
        stage += (f"As {n(second['domain']['orders'])} ordens deram {n(second['domain']['connected'])} "
                  f"ocorrências realizáveis e {n(second['merged']['distinct'])} classes após a triagem. "
                  f"As expansões e reversões deram {n(second['lifts']['generated'])} ocorrências em tamanho 12. "
                  f"A busca até oito decidiu as {n(sum(decisions['single11_dense_lift12_exact'].values()))} classes residuais.")
        if cat["13"]["classes"] == 0:
            stage += (r"\par O catálogo de distância 9 para \((13)\) ficou vazio. O lema dos quatro cortes "
                      r"dá, então, distância no máximo 10 para toda permutação de assinatura \((2,14)\).")
        else:
            stage += (r"\par Com os dois ramos e o caso positivo, o catálogo completo de "
                      + s("13") + f" tem {n(cat['13']['classes'])} classes de distância 9. "
                      + r"A geração de quatro cortes em \((2,14)\) tem " + n(generated(summary,"2-14"))
                      + " ocorrências e " + n(excluded["2-14"]) + " classes com horizonte dez esgotado.")
    else:
        stage += (r" O ramo em que a contraída de tamanho 11 exige uma primeira operação "
                  r"com menos de duas criações é a parte pendente para a prova de \((2,14)\).")
    if diameter_eleven:
        impact = r"Uma classe excluída no horizonte 10 tem distância 11 pela cota \(D(15)\le 11\). Logo, \(D(15)=11\)."
    elif complete:
        impact = (r"As Rodadas 7 a 12 dão cota 10 para os casos com pelo menos dois 2-ciclos. "
                  r"As Rodadas 13 a 16 completam os casos com exatamente um. "
                  r"O intervalo global permanece em \(10\le D(15)\le 11\). "
                  r"Restam \textbf{20 assinaturas}. Toda testemunha de distância 11, se existir, "
                  r"é reduzida e seus ciclos têm comprimento pelo menos três.")
    else:
        impact = (r"O intervalo global permanece em \(10\le D(15)\le 11\). "
                  r"Restam \textbf{21 assinaturas}, com \((2,14)\) como única assinatura com 2-ciclo.")
    return {
        "MainResult": main,
        "CatalogueResult": catalogue,
        "PairLayouts": n(sum(r["layouts"] for r in dense.values())),
        "PairOccurrences": n(sum(r["connected"] for r in dense.values())),
        "FiveGenerations": n(sum(generated(summary,f) for f in families)),
        "FiveResult": "Todas têm cota 10." if upper_five else "Uma decisão fornece distância 11.",
        "SinglePreview": r"O caso de sinais positivos e dois ramos em tamanho 11 cobrem \((13)\) e decidem \((2,14)\)." if complete
                         else r"Redução a \((12)\) de tamanho 11 e fechamento do ramo com duas criações.",
        "PairTable": table_rows(pair_table),
        "FiveTable": table_rows(five_table),
        "FiveDetailed": ("As cinco assinaturas têm distância no máximo dez." if upper_five else
                         "A busca esgota o horizonte dez em ao menos uma classe."),
        "UnsignedPatterns": n(summary["unsigned"]["patterns"]),
        "UnsignedConnected": n(summary["unsigned"]["connected"]),
        "SingleDetailed": stage,
        "ExtraAudit": (r"\item A contagem de ordens de cortes em tamanho 11 foi "
                       r"conferida pelo lema de Burnside, incluindo a reversão do percurso.") if complete else "",
        "DiameterResult": impact,
    }


if __name__ == "__main__":
    summary = json.loads(Path(sys.argv[1]).read_text())
    definitions = ["\\newcommand{\\" + name + "}{" + value + "}" for name, value in macros(summary).items()]
    Path(sys.argv[2]).write_text("\n".join(definitions) + "\n")
