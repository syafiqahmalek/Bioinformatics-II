
import requests
import pandas as pd
import time

from pathlib import Path
from datetime import datetime
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry


# SETTINGS
UNIPROT_API = "https://rest.uniprot.org/uniprotkb/search"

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

MINIMUM_SPECIES = 3
MAXIMUM_PROTEIN_LENGTH = 1000
MAXIMUM_PARTNERS = 20

BASE_FOLDER = Path(__file__).resolve().parent.parent
DATA_FOLDER = BASE_FOLDER / "data"


# CONNECTION WITH AUTOMATIC RETRIES
retry_strategy = Retry(
    total=5,
    connect=5,
    read=5,
    status=5,
    backoff_factor=1,
    status_forcelist=[429, 500, 502, 503, 504],
    allowed_methods=["GET"]
)

session = requests.Session()

session.mount(
    "https://",
    HTTPAdapter(max_retries=retry_strategy)
)


# RETRIEVE REVIEWED UNIPROT PROTEIN
def get_uniprot_protein(gene_name, organism_id):

    parameters = {
        "query": (
            f"gene_exact:{gene_name} AND "
            f"organism_id:{organism_id} AND "
            "reviewed:true"
        ),
        "format": "json",
        "size": 10
    }

    response = session.get(
        UNIPROT_API,
        params=parameters,
        timeout=60
    )

    response.raise_for_status()

    results = response.json().get("results", [])

    for protein in results:

        genes = protein.get("genes", [])

        gene_names = [
            gene.get("geneName", {}).get("value", "")
            for gene in genes
        ]

        if gene_name.upper() in [
            name.upper() for name in gene_names
        ]:

            return protein

    return None


# CHECK CONSERVATION ACROSS EIGHT SPECIES
def count_conserved_species(gene_name):

    count = 0

    for species_name, taxonomy_id in SPECIES.items():

        print(f"   Checking {species_name}...")

        protein = get_uniprot_protein(
            gene_name,
            taxonomy_id
        )

        if protein is not None:
            count += 1
            print(f"   Found in {species_name}")

        time.sleep(0.5)

    return count


# MAIN FILTERING FUNCTION
def filter_proteins():

    print("Starting RAD51 partner filtering...\n")

    # Find original STRING data
    ppi_files = sorted(
        DATA_FOLDER.glob("RAD51_PPI_*.csv")
    )

    if not ppi_files:
        raise FileNotFoundError(
            "RAD51 PPI CSV not found. Run retrieve_data.py first."
        )

    ppi_data = pd.read_csv(ppi_files[-1])

    if ppi_data.empty:
        raise ValueError(
            "STRING PPI file is empty. Check retrieve_data.py."
        )

    ppi_data = ppi_data.sort_values(
        by="combined_score",
        ascending=False
    )

    selected = []

    # Check each interaction partner
    for _, row in ppi_data.iterrows():

        gene_name = str(row["preferredName_B"])

        print(f"\nChecking {gene_name}...")

        # Retrieve reviewed human entry
        human_protein = get_uniprot_protein(
            gene_name,
            SPECIES["human"]
        )

        if human_protein is None:

            print("Skipped: no reviewed human UniProt entry.")
            continue

        # Check human protein sequence length
        sequence = human_protein.get(
            "sequence", {}
        ).get("value", "")

        if not sequence:

            print("Skipped: human sequence unavailable.")
            continue

        if len(sequence) > MAXIMUM_PROTEIN_LENGTH:

            print("Skipped: sequence exceeds 1000 amino acids.")
            continue

        # Check the same gene name in eight species
        conserved_count = count_conserved_species(
            gene_name
        )

        if conserved_count < MINIMUM_SPECIES:

            print(
                f"Skipped: found in only "
                f"{conserved_count}/8 species."
            )

            continue

        # Save qualifying protein
        selected.append({

            "gene_name": gene_name,

            "uniprot_accession":
                human_protein["primaryAccession"],

            "protein_length":
                len(sequence),

            "conserved_species_count":
                conserved_count,

            "sequence":
                sequence,

            "string_score":
                row["combined_score"]

        })

        print(
            f"ACCEPTED: {gene_name} "
            f"({conserved_count}/8 species)"
        )

        print(
            f"Total accepted: {len(selected)}/20"
        )

        # Stop after finding 20 qualifying partners
        if len(selected) == MAXIMUM_PARTNERS:
            break

    # Do not silently accept fewer than 20
    if len(selected) < MAXIMUM_PARTNERS:

        print(
            f"\nWARNING: Only {len(selected)} "
            f"qualifying partners were found."
        )

        print(
            "Check the available STRING results "
            "and UniProt records before continuing."
        )

    # Save results
    result = pd.DataFrame(selected)

    date = datetime.now().strftime("%Y-%m-%d")

    output_file = DATA_FOLDER / (
        f"RAD51_filtered_partners_{date}.csv"
    )

    result.to_csv(
        output_file,
        index=False
    )

    print("\n--------------------------------")
    print("FILTERING COMPLETED")
    print("--------------------------------")

    print(f"Qualifying partners: {len(result)}")

    print(f"Saved to: {output_file}")

    if not result.empty:

        print("\nSelected proteins:")

        print(
            result[
                [
                    "gene_name",
                    "protein_length",
                    "conserved_species_count"
                ]
            ].to_string(index=False)
        )



# RUN PROGRAM
if __name__ == "__main__":

    filter_proteins()