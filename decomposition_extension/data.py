"""25-trial fluoride-varnish dataset, assembled from the BraniV/FluorideVarnish repo
(historical arm-level, Cochrane-13 PFs, contemporary variance audit) and the
manuscript text (Agouropoulos, Oliveira, Jiang, Wu, Turska-Szybka).

D = 1 primary dentition, 0 permanent, Zeng (mixed) coded 0.5 in primary analysis.
"""
import numpy as np
import pandas as pd

cols = ["study", "year", "kind", "mT", "sT", "nT", "mC", "sC", "nC", "pf", "pf_se",
        "B", "dent", "cluster_m", "icc_prior", "round_h"]
rows = [
    # historical arm-level
    ("Koch", 1975, "arm", .90, 3.80, 60, 4.00, 3.75, 61),
    ("Modeer", 1984, "arm", 2.50, 3.10, 87, 3.70, 3.90, 107),
    ("Clark", 1985, "arm", 2.43, 3.09, 246, 3.11, 3.54, 234),
    ("Tewari", 1990, "arm", .55, 4.48, 311, 2.16, 4.12, 307),
    ("Bravo", 1997, "arm", 1.48, 1.53, 98, 2.58, 1.89, 116),
    ("Skold", 2005, "arm", .79, 1.67, 190, 1.85, 2.89, 181),
    ("Arruda", 2012, "arm", 4.61, 4.39, 113, 7.72, 5.84, 97),
    ("Tagliaferro", 2011, "arm", .33, 1.04, 91, .57, 1.39, 86),
    ("Milsom", 2011, "arm", .66, .73, 94, .63, .66, 95),
    # historical PF-only (Cochrane)
    ("Holm", 1984, "pf", .55, .078),
    ("Borutta", 1991, "pf", .29, .106),
    ("Hardman", 2007, "pf", -.18, .451),
    ("Gugwad", 2011, "pf", 1.88, .832),
    # contemporary
    ("Agouropoulos", 2014, "arm", 2.9, 5.3, 174, 3.0, 5.2, 154),
    ("Oliveira", 2014, "arm", 1.8, 3.9, 89, 2.5, 4.0, 92),
    ("Jiang", 2014, "arm", .2, .9, 137, .1, .5, 144),
    ("Munoz-Millan", 2018, "arm", 1.6, 2.4, 131, 2.1, 2.5, 144),
    ("Latifi-Xhemajli", 2019, "arm", 5.2, 10.5, 218, 10.1, 12.9, 209),
    ("McMahon", 2020, "arm", 3.5, 5.9, 577, 3.5, 4.9, 573),
    ("Wang", 2022, "arm", .38, 1.21, 2385, .61, 1.60, 2620),
    ("Wu", 2020, "arm", 1.46, np.nan, 853, 1.85, np.nan, 895),
    ("Turska-Szybka", 2021, "arm", 2.2, np.nan, 60, 3.3, np.nan, 53),
    ("Jayasinghe", 2022, "arm", 1.50, np.nan, 162, 1.97, np.nan, 161),
    ("Zeng", 2025, "arm", 2.05, 2.64, 79, 1.96, 2.56, 80),
    ("Ghasemi", 2025, "arm", .2, .77, 173, .8, 1.59, 179),
]
B1 = {"Tagliaferro", "Agouropoulos", "Jiang", "Munoz-Millan", "McMahon", "Wu",
      "Turska-Szybka", "Zeng", "Ghasemi"}
primary = {"Agouropoulos", "Oliveira", "Jiang", "Munoz-Millan", "Latifi-Xhemajli",
           "McMahon", "Turska-Szybka"}
cluster = {"Wang": (40, "wang"), "Ghasemi": (88, "generic"), "Agouropoulos": (33, "generic")}
# rounding precision on the log-mean variance: Jiang means to 0.1; Turska increments are
# differences of two means each rounded to 0.1 -> effective h^2 = 2*0.01
round_h2 = {"Jiang": 0.1 ** 2, "Turska-Szybka": 2 * 0.1 ** 2}


#follow-up (months) of the increment analyzed
followup = {"Koch": 12, "Modeer": 36, "Holm": 24, "Clark": 30, "Tewari": 30, "Borutta": 24,
            "Bravo": 24, "Skold": 36, "Hardman": 24, "Tagliaferro": 24, "Gugwad": 12,
            "Milsom": 36, "Arruda": 12,
            "Agouropoulos": 24, "Oliveira": 24, "Jiang": 24, "Munoz-Millan": 24,
            "Latifi-Xhemajli": 24, "McMahon": 24, "Wang": 24, "Wu": 36, "Turska-Szybka": 12,
            "Jayasinghe": 24, "Zeng": 24, "Ghasemi": 6}

#comparator codes that are open to judgement (probability that B = 1)
AMBIGUOUS_B = {"Tagliaferro": 0.5, "Turska-Szybka": 0.5, "Ghasemi": 0.5}


def load(zeng_dent=0.5):
    recs = []
    for r in rows:
        name, year, kind = r[:3]
        d = dict(study=name, year=year, kind=kind)
        if kind == "arm":
            d.update(mT=r[3], sT=r[4], nT=r[5], mC=r[6], sC=r[7], nC=r[8])
        else:
            d.update(pf=r[3], pf_se=r[4])
        d["B"] = int(name in B1)
        d["D"] = 1.0 if name in primary else (zeng_dent if name == "Zeng" else 0.0)
        m, pr = cluster.get(name, (1, None))
        d["m"], d["icc"] = m, pr
        d["h2"] = round_h2.get(name, 0.0)
        d["months"] = followup[name]
        recs.append(d)
    df = pd.DataFrame(recs)
    df["t"] = (df.year - 2000) / 10
    df["era"] = np.where(df.year <= 2012, "historical", "contemporary")
    return df


if __name__ == "__main__":
    df = load()
    print(df[["study", "year", "kind", "B", "D"]].to_string())
    print(pd.crosstab([df.era, df.D], df.B, margins=True))
