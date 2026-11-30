"""Table S1 of Liu et al. 2026 (Science 394:525, doi 10.1126/science.aef3063) from the supplementary PDF
to a tab-separated file.

In the text of the PDF the species and the period ("historical", "modern") are merged cells that land in
the middle of their block of rows, so they are not read row by row: the period of a bird is taken from its
sampling year, a new species starts when the years go back from modern to historical, and the species
names are the genus/epithet words found outside the rows, in order.
"""
import re
import sys

import pdfplumber

pdf_path, out_path = sys.argv[1], sys.argv[2]
lines = []
with pdfplumber.open(pdf_path) as pdf:
    start = next(i for i, p in enumerate(pdf.pages) if (p.extract_text() or "").lstrip().startswith("Table S1"))
    for p in pdf.pages[start:]:
        t = p.extract_text() or ""
        if t.lstrip().startswith("Table S2"):
            break
        lines += t.splitlines()

row = re.compile(
    r"(KIZ_[A-Za-z0-9_\-]+)\s?(\*?)\s(\S+)\s(.+?)\s((?:19|20)\d{2})\s(\d+\.\d+)\s(\d+\.\d+)\s"
    r"(\d+(?:\.\d+)?)\s?(\*?)\s(\d+)\s(\d+(?:\.\d+)?)\s(0\.\d+)\s(CR[XR]\d+)\s(This study|ref\. ?\d+)")
birds, names, genus = [], [], None
for line in lines:
    m = row.search(line)
    outside = line[:m.start()] if m else line
    if not m and not re.fullmatch(r"\s*([A-Z]?[a-z]+\s*){1,3}", line):
        continue                                    # header, caption and footnote lines
    for word in outside.split():
        if word in ("historical", "modern"):
            continue
        if re.fullmatch(r"[A-Z][a-z]+", word):
            genus = word
        elif re.fullmatch(r"[a-z]+", word) and genus:
            names.append(f"{genus} {word}")
            genus = None
    if m:
        birds.append({"voucher": m.group(1), "tissue": m.group(3), "locality": m.group(4), "year": m.group(5),
                      "latitude": m.group(6), "longitude": m.group(7), "coverage": m.group(8), "insert_size": m.group(10),
                      "mapping_quality": m.group(11), "h_paper": m.group(12), "accession": m.group(13),
                      "data_source": m.group(14), "assembly_bird_downsampled": "yes" if (m.group(2) or m.group(9)) else "no"})
block, previous = -1, "modern"
for b in birds:
    b["period"] = "historical" if int(b["year"]) < 1990 else "modern"
    if b["period"] == "historical" and previous == "modern":
        block += 1
    previous = b["period"]
    b["block"] = block
if block + 1 != len(names):
    sys.exit(f"{block + 1} blocks of birds but {len(names)} species names: {names}")
header = ["species", "period", "voucher", "tissue", "locality", "year", "latitude", "longitude", "coverage", "insert_size",
          "mapping_quality", "h_paper", "accession", "data_source", "assembly_bird_downsampled"]
with open(out_path, "w") as out:
    out.write("\t".join(header) + "\n")
    for b in birds:
        b["species"] = names[b["block"]]
        out.write("\t".join(b[k] for k in header) + "\n")
print(len(birds), "birds;", len(names), "species;", sum(b["period"] == "historical" for b in birds), "historical;",
      sum(b["period"] == "modern" for b in birds), "modern;",
      "toepads among modern:", sum(b["period"] == "modern" and b["tissue"] == "toepad" for b in birds),
      "; non-toepads among historical:", sum(b["period"] == "historical" and b["tissue"] != "toepad" for b in birds))
