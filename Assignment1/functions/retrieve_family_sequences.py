
import requests
import pandas as pd
import json
import time
from pathlib import Path
from datetime import datetime
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry


UNIPROT_API = "https://rest.uniprot.org/uniprotkb"

BASE_FOLDER = Path(__file__).resolve().parent.parent
DATA_FOLDER = BASE_FOLDER / "data"

SPECIES = {
    "human": 9606,
    "mouse": 10090,
    "rat": 10116,
    "bovine": 9913,
    "chicken": 9031,
    "frog": 8355,
    "zebrafish": 7955,
    "fruit_fly": 7227
}


def create_session():
    retry = Retry(
        total=5,
        connect=5,
        read=5,
        status=5,
        backoff_factor=1,
        status_forcelist=[429, 500, 502, 503, 504],
        allowed_methods=["GET"]
    )

    session = requests.Session()
    adapter = HTTPAdapter(max_retries=retry)
    session.mount("https://", adapter)

    return session


SESSION = create_session()


def retrieve_protein(gene_name, species_name, taxonomy_id):
    """Retrieve a reviewed UniProt sequence with an exact gene name."""

    url = f"{UNIPROT_API}/search"

    parameters = {
        "query": (
            f"gene_exact:{gene_name} AND "
            f"organism_id:{taxonomy_id} AND "
            "reviewed:true"
        ),
        "format": "json",
        "size": 10
    }

    response = SESSION.get(
        url,
        params=parameters,
        timeout=60
    )

    response.raise_for_status()

    results = response.json().get("results", [])

    for protein in results:
        genes = protein.get("genes", [])

        names = [
            item.get("geneName", {}).get("value", "")
            for item in genes
        ]

        if gene_name.upper() not in [
            name.upper() for name in names
        ]:
            continue

        sequence = protein.get("sequence", {}).get("value", "")

        if not sequence:
            continue

        return {
            "gene_name": gene_name,
            "species": species_name,
            "taxonomy_id": taxonomy_id,
            "uniprot_accession": protein["primaryAccession"],
            "sequence_length": len(sequence),
            "sequence": sequence
        }

    return None


def main():

    DATA_FOLDER.mkdir(parents=True, exist_ok=True)

    filtered_files = sorted(
        DATA_FOLDER.glob("RAD51_filtered_partners_*.csv")
    )

    if not filtered_files:
        raise FileNotFoundError(
            "Filtered partner CSV not found."
        )

    partners = pd.read_csv(filtered_files[-1])

    if len(partners) != 20:
        raise ValueError("Expected exactly 20 filtered partners.")

    genes = ["RAD51"] + partners["gene_name"].dropna().tolist()

    print(f"Retrieving sequences for {len(genes)} protein families.")
    print(f"Species to check: {len(SPECIES)}")
    print("This may take a few minutes.\n")

    all_sequences = []
    fasta_records = []

    for gene_index, gene in enumerate(genes, start=1):

        print(f"\nFamily {gene_index}/21: {gene}")

        found = 0

        for species_name, taxonomy_id in SPECIES.items():

            print(f"  Checking {species_name}...", end=" ")

            try:
                result = retrieve_protein(
                    gene,
                    species_name,
                    taxonomy_id
                )

                if result:
                    all_sequences.append(result)

                    fasta_records.append(
                        f">{gene}|{species_name}|"
                        f"{result['uniprot_accession']}\n"
                        f"{result['sequence']}"
                    )

                    found += 1
                    print(
                        f"Found ({result['sequence_length']} aa)"
                    )
                else:
                    print("Not found")

            except requests.RequestException as error:
                print(f"Request failed: {error}")

            time.sleep(0.3)

        print(f"  Total found: {found}/8 species")

    date = datetime.now().strftime("%Y-%m-%d")

    # Save sequence table.
    csv_file = DATA_FOLDER / (
        f"RAD51_all_family_sequences_{date}.csv"
    )

    sequence_data = pd.DataFrame(all_sequences)
    sequence_data.to_csv(csv_file, index=False)

    # Save FASTA file.
    fasta_file = DATA_FOLDER / (
        f"RAD51_all_family_sequences_{date}.fasta"
    )

    with open(fasta_file, "w", encoding="utf-8") as file:
        file.write("\n".join(fasta_records) + "\n")

    # Save metadata.
    metadata = {
        "retrieval_date": date,
        "seed_protein": "RAD51",
        "number_of_families": len(genes),
        "species": SPECIES,
        "total_sequences": len(all_sequences),
        "sequences_per_family": {
            gene: sum(
                item["gene_name"] == gene
                for item in all_sequences
            )
            for gene in genes
        }
    }

    metadata_file = DATA_FOLDER / (
        f"RAD51_all_family_metadata_{date}.json"
    )

    with open(metadata_file, "w", encoding="utf-8") as file:
        json.dump(metadata, file, indent=4)

    print("\n--------------------------------")
    print("FAMILY SEQUENCE RETRIEVAL COMPLETE")
    print("--------------------------------")

    print(f"Protein families: {len(genes)}")
    print(f"Total sequences: {len(all_sequences)}")
    print(f"CSV: {csv_file}")
    print(f"FASTA: {fasta_file}")
    print(f"Metadata: {metadata_file}")


if __name__ == "__main__":
    main()
