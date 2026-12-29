import json
with open("GCF_001907235.1.json", "r") as file:
    data = json.load(file)
gene_kos = {}
for feature in data["features"]:
    for xref in feature.get("db_xrefs", []):
        if xref.startswith("KEGG:"):
            ko = xref.split(":")[1]

            if feature["locus"] not in gene_kos:
                gene_kos[feature["locus"]] = []
            gene_kos[feature["locus"]].append(ko)

print("Number of KO identifiers found:", sum(len(kos) for kos in gene_kos.values()))
print(list(gene_kos.items())[:10])  # Print first 10 gene-KO pairs

gene_gos = {}
for feature in data["features"]:
    for xref in feature.get("db_xrefs", []):
        if xref.startswith("GO:"):
            go = xref.split(":")[1]

            if feature["locus"] not in gene_gos:
                gene_gos[feature["locus"]] = []
            gene_gos[feature["locus"]].append(go)

print("Number of GO identifiers found:", sum(len(gos) for gos in gene_gos.values()))
print(list(gene_gos.items())[:10])  # Print first 10 gene-GO pairs
print("Number of GO identifiers found:", len(gene_gos))

gene_ecs = {}
for feature in data["features"]:
    for xref in feature.get("db_xrefs", []):
        if xref.startswith("EC:"):
            ec = xref.split(":")[1]

            if feature["locus"] not in gene_ecs:
                gene_ecs[feature["locus"]] = []
            gene_ecs[feature["locus"]].append(ec)

print("Number of EC identifiers found:", sum(len(ecs) for ecs in gene_ecs.values()))
print(list(gene_ecs.items())[:10])  # Print first 10 gene-EC pairs
print("Number of EC identifiers found:", len(gene_ecs)) 

gene_amr ={}
for feature in data["features"]:
    for expert in feature.get("expert", []):
        if expert["type"] == "amrfinder":
            ams = expert["gene"]
            if feature["locus"] not in gene_amr:
                gene_amr[feature["locus"]] = []
            gene_amr[feature["locus"]].append(ams)

print("Number of AMR identifiers found:", sum(len(ams) for ams in gene_amr.values()))
print(list(gene_amr.items())[:10])  # Print first 10 gene-AMR pairs
print("Number of AMR identifiers found:", len(gene_amr))