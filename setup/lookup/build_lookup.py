"""Where the reads of every bird of Liu et al. 2026 (Table S1) and the reference of every species are.

Written once, on 26 Nov 2026, from four sources kept next to this script; run again only if one of them changes.

  Liu2026_tableS1.tsv     Table S1 of the paper (birds, experiment accession CRX..., values they report). Not
                          kept in this repository: made from the supplement of the paper (science.aef3063_sm.pdf,
                          doi 10.1126/science.aef3063) with analysis/00_parse_tableS1.py, and put next to this script
  CRA*.find.txt           folders of the two projects of the Genome Sequence Archive (lftp find), which say in
                          which folder each run (CRR...) is
  assembly_birds.raw      the bird each species' genome was assembled from: the runs named <bird>_autosomes of
                          project CRA020079, with the species the archive gives them
  scidb_files.raw         the assemblies of the Science Data Bank deposit doi 10.57760/sciencedb.17191
                          (name, file id, md5, size of the zip), for the species of Table S1

The run of an experiment was read from the browse pages of the archive (ngdc.cncb.ac.cn/gsa/browse/<project>),
which list every experiment with its run. For the birds of Table S1 the run number is the experiment number
plus a constant for each batch of submissions (checked for all 588 birds), with two exceptions where Table S1
gives the accession of another bird.

Output: birds.tsv (one line a bird), assemblies.tsv (one line a species) and gaoligong_runs.tsv (the birds of the
species that have a reference, with it: what the scripts of setup/ read).
Use:  python build_lookup.py
"""
import re

import pandas as pd

# experiment number -> run number, by project and range of experiment numbers
OFFSETS = [
    ("CRA032748", "gsa5", 2113187, 2113615, 155823),
    ("CRA032748", "gsa5", 2379734, 2379748, 165958),
    ("CRA032748", "gsa5", 3549374, 3549374, 205147),
    ("CRA020079", "gsa6", 1241605, 1242204, 114135),
]
# birds whose accession in Table S1 is that of another bird: the experiment and the run the archive has under
# their name
CORRECTED = {"KIZ_011093": ("CRX2379748", "CRR2545706"), "KIZ_GLGS6349": ("CRX2116523", "CRR2272518")}
# species the archive files under another name
ARCHIVE_NAME = {"Cyornis whitei": "Cyornis banyumas", "Schoeniparus cinereus": "Alcippe cinerea"}

table = pd.read_table("Liu2026_tableS1.tsv", dtype=str)

folders = {}
for project in ["CRA032748", "CRA020079"]:
    for line in open(f"{project}.find.txt"):
        found = re.fullmatch(r"/(gsa\d/CRA\d+(?:/\d+)?)/(CRR\d+)/", line.strip())
        if found:
            folders[found.group(2)] = f"{found.group(1)}/{found.group(2)}"


def run_of(accession):
    number = int(accession[3:])
    for project, _, first, last, offset in OFFSETS:
        if first <= number <= last:
            return f"CRR{number + offset}"
    raise ValueError(f"no rule for {accession}")


codes, rows = {}, []
for species in table["species"].unique():
    genus, epithet = species.split()[:2]
    code = (genus[:2] + epithet[:2]).upper()
    n = 2
    while code in codes.values():           # two species with the same four letters: one more letter of the epithet
        n += 1
        code = (genus[:2] + epithet[:n]).upper()
    codes[species] = code
for _, bird in table.iterrows():
    if bird["voucher"] in CORRECTED:
        accession, run = CORRECTED[bird["voucher"]]
    else:
        accession, run = bird["accession"], run_of(bird["accession"])
    if run not in folders:
        raise ValueError(f"{bird['voucher']}: run {run} is not in the folder lists")
    rows.append({
        "code": codes[bird["species"]], "species": bird["species"], "period": bird["period"], "voucher": bird["voucher"],
        "accession_table_s1": bird["accession"], "accession": accession, "run": run, "archive_folder": folders[run],
        "year": bird["year"], "latitude": bird["latitude"], "longitude": bird["longitude"], "tissue": bird["tissue"],
        "coverage": bird["coverage"], "insert_size": bird["insert_size"], "h_paper": bird["h_paper"],
        "data_source": bird["data_source"], "assembly_bird_downsampled": bird["assembly_bird_downsampled"],
    })
birds = pd.DataFrame(rows)
assert not birds["run"].duplicated().any() and not birds["voucher"].duplicated().any()
birds.to_csv("birds.tsv", sep="\t", index=False)

assembly_bird = dict(reversed(pair.split("=")) for pair in open("assembly_birds.raw").read().strip().split(";"))
files = {line.split()[0]: line.split()[1:] for line in open("scidb_files.raw")}
rows = []
for species, code in codes.items():
    period = birds[birds["species"] == species]["period"].value_counts()
    row = {"code": code, "species": species, "archive_species": ARCHIVE_NAME.get(species, species),
           "museum_birds": int(period.get("historical", 0)), "modern_birds": int(period.get("modern", 0)),
           "assembly_bird": "", "zip": "", "file_id": "", "md5": "", "zip_bytes": ""}
    bird = assembly_bird.get(row["archive_species"])
    name = next((n for n in (bird, f"{bird}_autosomes") if n in files), None) if bird else None
    if name:
        row.update(assembly_bird=bird, zip=f"{name}.zip", file_id=files[name][0], md5=files[name][1], zip_bytes=files[name][2])
    rows.append(row)
assemblies = pd.DataFrame(rows)
assemblies.to_csv("assemblies.tsv", sep="\t", index=False)

# the table the scripts of setup/ read: the birds of the species that have a reference, with that reference
runs = birds.merge(assemblies[assemblies["file_id"] != ""][["code", "assembly_bird", "file_id", "md5"]], on="code")
runs = runs.rename(columns={"file_id": "assembly_file_id", "md5": "assembly_md5"})
runs[["code", "species", "period", "voucher", "run", "archive_folder", "year", "latitude", "longitude", "tissue", "coverage",
      "insert_size", "h_paper", "accession", "data_source", "assembly_bird_downsampled", "assembly_bird", "assembly_file_id",
      "assembly_md5"]].to_csv("gaoligong_runs.tsv", sep="\t", index=False)
print(f"{len(birds)} birds, {birds['code'].nunique()} species; species without an assembly in the deposit: "
      + ", ".join(assemblies[assemblies["file_id"] == ""]["species"]))
