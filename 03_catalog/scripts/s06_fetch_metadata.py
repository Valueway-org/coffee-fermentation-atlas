"""手順2：見直す集合の全 run（ENA filereport・下の FIELDS の項目）と BioSample（NCBI・全属性）と BioProject（NCBI XML）を取る。
使い方: python3 s06_fetch_metadata.py  （対象は review_set.txt の 1 列目）"""
import csv, io, json, os, re, sys, xml.etree.ElementTree as ET
sys.path.insert(0, os.path.dirname(__file__))
from common import get, EUTILS, BASE

FIELDS = ("run_accession,experiment_accession,experiment_alias,experiment_title,run_alias,sample_accession,secondary_sample_accession,"
          "sample_alias,sample_title,sample_description,study_accession,secondary_study_accession,study_title,library_name,library_strategy,"
          "library_source,library_selection,library_layout,library_construction_protocol,instrument_platform,instrument_model,base_count,"
          "read_count,country,location,lat,lon,altitude,elevation,collection_date,isolation_source,scientific_name,tax_id,cultivar,variety,"
          "environment_biome,environment_feature,environment_material,broad_scale_environmental_context,local_environmental_context,"
          "environmental_medium,target_gene,temperature,ph,experimental_factor,first_public,center_name,description")
review = [l.split("\t")[0].strip() for l in open(os.path.join(os.path.dirname(__file__), "review_set.txt")) if l.strip() and not l.startswith("#")]
allruns = []
for p in review:
    txt = get("https://www.ebi.ac.uk/ena/portal/api/filereport", {"accession": p, "result": "read_run", "fields": FIELDS, "format": "tsv"}, sub="ena_filereport")
    rows = list(csv.DictReader(io.StringIO(txt), delimiter="\t"))
    for r in rows:
        r["review_project"] = p
    allruns += rows
    print(p, len(rows))
json.dump(allruns, open(os.path.join(BASE, "raw", "s06_runs.json"), "w"), ensure_ascii=False)

# BioSample（NCBI）
samples = sorted({r["sample_accession"] for r in allruns if r["sample_accession"]})
bs = {}
for i in range(0, len(samples), 100):
    chunk = samples[i:i + 100]
    term = " OR ".join(f"{s}[accn]" for s in chunk)
    j = json.loads(get(EUTILS + "esearch.fcgi", {"db": "biosample", "term": term, "retmode": "json", "retmax": 200}, sub="esearch", ext="json"))
    ids = j["esearchresult"]["idlist"]
    if not ids:
        continue
    x = get(EUTILS + "efetch.fcgi", {"db": "biosample", "id": ",".join(ids)}, sub="biosample_xml", ext="xml")
    root = ET.fromstring(x)
    for b in root.findall("BioSample"):
        acc = b.get("accession")
        d = {"_title": (b.findtext("Description/Title") or ""), "_organism": b.find("Description/Organism").get("taxonomy_name") if b.find("Description/Organism") is not None else "",
             "_package": b.findtext("Package") or "", "_sample_name": "", "_sra": "",
             "_comment": " ".join((p.text or "") for p in b.findall("Description/Comment/Paragraph"))}
        for idn in b.findall("Ids/Id"):
            if idn.get("db_label") == "Sample name":
                d["_sample_name"] = idn.text
            if idn.get("db") == "SRA":
                d["_sra"] = idn.text
        ext = [f"{e.get('db') or e.get('label','')}" for e in b.findall("Ids/Id")]
        d["_other_ids"] = ";".join(f"{e.get('db') or e.get('db_label')}={e.text}" for e in b.findall("Ids/Id"))
        for a in b.findall("Attributes/Attribute"):
            d[a.get("attribute_name")] = (a.text or "").strip()
        bs[acc] = d
        # SAMEA の場合、NCBI 側で primary が SAMN でなくても accession= は SAMEA のまま
    print("biosample", len(bs), "/", len(samples))
json.dump(bs, open(os.path.join(BASE, "raw", "s06_biosamples.json"), "w"), ensure_ascii=False)

# BioProject（NCBI XML）
bp = {}
for p in review:
    j = json.loads(get(EUTILS + "esearch.fcgi", {"db": "bioproject", "term": f"{p}[Project Accession]", "retmode": "json"}, sub="esearch", ext="json"))
    ids = j["esearchresult"]["idlist"]
    if not ids:
        continue
    x = get(EUTILS + "efetch.fcgi", {"db": "bioproject", "id": ids[0], "retmode": "xml"}, sub="bioproject_xml", ext="xml")
    root = ET.fromstring(x)
    pr = root.find(".//Project")
    bp[p] = {"title": root.findtext(".//ProjectDescr/Title") or "", "description": re.sub(r"\s+", " ", root.findtext(".//ProjectDescr/Description") or ""),
             "publications": [{"id": pub.get("id"), "db": pub.findtext("DbType"), "title": pub.findtext(".//Title")} for pub in root.findall(".//ProjectDescr/Publication")],
             "submitter": root.findtext(".//Submission/Description/Organization/Name") or "",
             "registration": (root.find(".//ProjectReleaseDate").text if root.find(".//ProjectReleaseDate") is not None else "")}
json.dump(bp, open(os.path.join(BASE, "raw", "s06_bioprojects.json"), "w"), ensure_ascii=False, indent=1)
print("bioprojects", len(bp))
