import json
import argparse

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
    # Extract GO identifiers
    for feature in data["features"]:
        for xref in feature.get("db_xrefs", []):
            if xref.startswith("GO:"):
                go = xref.split(":")[1]

                if feature["locus"] not in gene_gos:
                    gene_gos[feature["locus"]] = []
                gene_gos[feature["locus"]].append(go)

    # Extract EC identifiers
    for feature in data["features"]:
        for xref in feature.get("db_xrefs", []):
            if xref.startswith("EC:"):
                ec = xref.split(":")[1]

                if feature["locus"] not in gene_ecs:
                    gene_ecs[feature["locus"]] = []
                gene_ecs[feature["locus"]].append(ec)

    # Extract AMR identifiers
    for feature in data["features"]:
        for expert in feature.get("expert", []):
            if expert["type"] == "amrfinder":
                ams = expert["gene"]
                if feature["locus"] not in gene_amr:
                    gene_amr[feature["locus"]] = []
                gene_amr[feature["locus"]].append(ams)

    return {"KO": gene_kos, "GO": gene_gos, "EC": gene_ecs, "AMR": gene_amr}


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

# Command line interface
def main():
    # parse command line arguments
    parser = argparse.ArgumentParser(description="Extract and compare bakta JSON annotations from two genomes")
    parser.add_argument("file1", help="First bakta JSON file")
    parser.add_argument("file2", nargs="?", help="Second bakta JSON file")
    parser.add_argument(
        "--extract",
        choices=["KO", "GO", "EC", "AMR"],
        help="Extract specific annotations from one bakta JSON file",
    )
    args = parser.parse_args()

    # run function to extract annotations from both files or extract specific annotations from one file
    file1_annotations = extract_annotations(args.file1)
    if args.extract:
        print(f"\nlist of {args.extract} annotations:")
        selected_annotation = file1_annotations[args.extract]
        for locus, annotations in selected_annotation.items():
            for annotation in annotations:
                print(locus, annotation)
        print(f"{args.extract} annotations found : {len(selected_annotation)} loci")

    else:
        if not args.file2:
            parser.error("Please provide a second bakta JSON file for comparison.")
        file2_annotations = extract_annotations(args.file2)

        # compare the annotations
        shared_kos, unique_kos_1, unique_kos_2 = compare_annotations(file1_annotations["KO"], file2_annotations["KO"])
        shared_gos, unique_gos_1, unique_gos_2 = compare_annotations(file1_annotations["GO"], file2_annotations["GO"])
        shared_ecs, unique_ecs_1, unique_ecs_2 = compare_annotations(file1_annotations["EC"], file2_annotations["EC"])
        shared_amr, unique_amr_1, unique_amr_2 = compare_annotations(file1_annotations["AMR"], file2_annotations["AMR"])

        # print the results
        print("Results of comparison between", args.file1, "and", args.file2)
        print("===============================================")
        print("Shared KOs:", len(shared_kos))
        print("Unique KOs in file 1:", len(unique_kos_1))
        print("Unique KOs in file 2:", len(unique_kos_2))
        print("================================================")
        print("Shared GOs:", len(shared_gos))
        print("Unique GOs in file 1:", len(unique_gos_1))   
        print("Unique GOs in file 2:", len(unique_gos_2))
        print("================================================")
        print("Shared ECs:", len(shared_ecs))
        print("Unique ECs in file 1:", len(unique_ecs_1))
        print("Unique ECs in file 2:", len(unique_ecs_2))
        print("================================================")
        print("Shared AMRs:", len(shared_amr))
        print("Unique AMRs in file 1:", len(unique_amr_1))
        print("Unique AMRs in file 2:", len(unique_amr_2))
        print("================================================")


if __name__ == "__main__":
    main()