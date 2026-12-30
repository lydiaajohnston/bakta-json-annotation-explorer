import json

def extract_annotations(json_file):
    with open(json_file, "r") as file:
         data = json.load(file)
    gene_kos = {}
    gene_gos = {}
    gene_ecs = {}
    gene_amr = {}

    # Extract KO identifiers
    for feature in data["features"]:
        for xref in feature.get("db_xrefs", []):
            if xref.startswith("KEGG:"):
                ko = xref.split(":")[1]

                if feature["locus"] not in gene_kos:
                    gene_kos[feature["locus"]] = []
                gene_kos[feature["locus"]].append(ko)

    print("Number of KO identifiers found:", sum(len(kos) for kos in gene_kos.values()))
    print(list(gene_kos.items())[:10])  # Print first 10 gene-KO pairs

    # Extract GO identifiers
    for feature in data["features"]:
        for xref in feature.get("db_xrefs", []):
            if xref.startswith("GO:"):
                go = xref.split(":")[1]

                if feature["locus"] not in gene_gos:
                    gene_gos[feature["locus"]] = []
                gene_gos[feature["locus"]].append(go)

    print("Number of GO identifiers found:", sum(len(gos) for gos in gene_gos.values()))
    print(list(gene_gos.items())[:10])  # Print first 10 gene-GO pairs
    print("Number of unique GO identifiers found:", len(gene_gos))

    # Extract EC identifiers
    for feature in data["features"]:
        for xref in feature.get("db_xrefs", []):
            if xref.startswith("EC:"):
                ec = xref.split(":")[1]

                if feature["locus"] not in gene_ecs:
                    gene_ecs[feature["locus"]] = []
                gene_ecs[feature["locus"]].append(ec)

    print("Number of EC identifiers found:", sum(len(ecs) for ecs in gene_ecs.values()))
    print(list(gene_ecs.items())[:10])  # Print first 10 gene-EC pairs
    print("Number of unique EC identifiers found:", len(gene_ecs))

    # Extract AMR identifiers
    for feature in data["features"]:
        for expert in feature.get("expert", []):
            if expert["type"] == "amrfinder":
                ams = expert["gene"]
                if feature["locus"] not in gene_amr:
                    gene_amr[feature["locus"]] = []
                gene_amr[feature["locus"]].append(ams)

    print("Number of AMR identifiers found:", sum(len(ams) for ams in gene_amr.values()))
    print(list(gene_amr.items())[:10])  # Print first 10 gene-AMR pairs
    print("Number of unique AMR identifiers found:", len(gene_amr))

    return {"KO": gene_kos, "GO": gene_gos, "EC": gene_ecs, "AMR": gene_amr}

genome_1 = extract_annotations("GCF_001907235.1.json")
genome_2 = extract_annotations("GCF_003858495.1.json")

genome_1_kos = set()
for kos in genome_1["KO"].values():
    for ko in kos:
        genome_1_kos.add(ko)

genome_2_kos = set()
for kos in genome_2["KO"].values():
    for ko in kos:
        genome_2_kos.add(ko)

shared_kos = genome_1_kos & genome_2_kos
genome_1_unique = genome_1_kos - genome_2_kos
genome_2_unique = genome_2_kos - genome_1_kos
print("Number of shared KOs:", len(shared_kos))
print("Number of unique KOs in genome 1:", len(genome_1_unique))
print("Number of unique KOs in genome 2:", len(genome_2_unique))


def compare_annotations(annotations_1, annotations_2):
    annotation_1 = set()
    annotation_2 = set()
    for annotations_list in annotations_1.values():
        for annotation in annotations_list:
            annotation_1.add(annotation)
    for annotations_list in annotations_2.values():
        for annotation in annotations_list:
            annotation_2.add(annotation)    
    shared_annotations = annotation_1 & annotation_2
    unique_annotations_1 = annotation_1 - annotation_2
    unique_annotations_2 = annotation_2 - annotation_1

    return shared_annotations, unique_annotations_1, unique_annotations_2

    # Test AMR comparison
shared_amrs, unique_amrs_1, unique_amrs_2 = compare_annotations(
    genome_1["AMR"], genome_2["AMR"]
)

print("Shared AMR identifiers:", len(shared_amrs))
print("Genome 1 unique AMR identifiers:", len(unique_amrs_1))
print("Genome 2 unique AMR identifiers:", len(unique_amrs_2))