
import requests
import pandas as pd
from pathlib import Path
from datetime import datetime
import time

UNIPROT_API = "https://rest.uniprot.org/uniprotkb"

BASE_FOLDER = Path(__file__).resolve().parent.parent
DATA_FOLDER = BASE_FOLDER / "data"

SEED_PROTEIN = "RAD51"
HUMAN_TAXONOMY_ID = 9606


def get_human_seed(gene_name):
    """Find the reviewed human UniProt entry for the seed protein."""

    url = f"{UNIPROT_API}/search"

    parameters = {
        "query": (
            f"gene_exact:{gene_name} AND "
            f"organism_id:{HUMAN_TAXONOMY_ID} AND "
            "reviewed:true"
        ),
        "format": "json",
        "size": 5
    }

    response = requests.get(url, params=parameters, timeout=60)
    response.raise_for_status()

    results = response.json().get("results", [])

    if not results:
        raise ValueError(f"No reviewed human entry found for {gene_name}")

    for protein in results:
        genes = protein.get("genes", [])
        names = [
            gene.get("geneName", {}).get("value", "")
            for gene in genes
        ]

        if gene_name.upper() in [name.upper() for name in names]:
            return {
                "gene_name": gene_name,
                "uniprot_accession": protein["primaryAccession"]
            }

    raise ValueError(f"Exact gene match not found for {gene_name}")


def retrieve_sequence(accession):
    """Retrieve one reviewed UniProt protein sequence."""

    url = f"{UNIPROT_API}/{accession}.json"

    response = requests.get(url, timeout=60)
    response.raise_for_status()

    protein = response.json()

    if "reviewed" not in protein.get("entryType", "").lower():
        raise ValueError(f"{accession} is not a reviewed UniProt entry")

    sequence = protein.get("sequence", {}).get("value", "")

    if not sequence:
        raise ValueError(f"No sequence found for {accession}")

    return sequence


def main():

    filtered_files = sorted(
        DATA_FOLDER.glob("RAD51_filtered_partners_*.csv")
    )

    if not filtered_files:
        raise FileNotFoundError(
            "Filtered partner CSV not found. Run filter_proteins.py first."
        )

    partners = pd.read_csv(filtered_files[-1])

    if len(partners) != 20:
        raise ValueError(
            f"Expected 20 partners, but found {len(partners)}. "
            "Check the filtering results before continuing."
        )

    seed = get_human_seed(SEED_PROTEIN)

    # Add RAD51 as the first protein
    proteins = [seed]

    # Add the 20 filtered interaction partners
    for _, row in partners.iterrows():
        proteins.append({
            "gene_name": row["gene_name"],
            "uniprot_accession": row["uniprot_accession"]
        })

    sequences = []
    fasta_records = []

    print("Retrieving sequences for 21 proteins...\n")

    for index, protein in enumerate(proteins, start=1):

        gene = protein["gene_name"]
        accession = protein["uniprot_accession"]

        print(f"{index}/21: Retrieving {gene} ({accession})")

        sequence = retrieve_sequence(accession)

        sequences.append({
            "gene_name": gene,
            "uniprot_accession": accession,
            "sequence_length": len(sequence),
            "sequence": sequence
        })

        fasta_records.append(
            f">{gene}|{accession}\n{sequence}"
        )

        time.sleep(0.2)

    date = datetime.now().strftime("%Y-%m-%d")

    fasta_file = DATA_FOLDER / (
        f"RAD51_family_sequences_{date}.fasta"
    )

    csv_file = DATA_FOLDER / (
        f"RAD51_family_sequences_{date}.csv"
    )

    # Save all sequences in FASTA format
    with open(fasta_file, "w", encoding="utf-8") as file:
        file.write("\n".join(fasta_records) + "\n")

    # Save sequence information in CSV format
    sequence_data = pd.DataFrame(sequences)
    sequence_data.to_csv(csv_file, index=False)

    print("\nSequence retrieval completed!")
    print(f"Total proteins: {len(sequence_data)}")
    print(f"FASTA file: {fasta_file}")
    print(f"CSV file: {csv_file}")


if __name__ == "__main__":
    main()