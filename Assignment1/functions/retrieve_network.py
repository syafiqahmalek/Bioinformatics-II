
import requests
import pandas as pd
import json
from pathlib import Path
from datetime import datetime
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry


STRING_API = "https://string-db.org/api"
SPECIES = 9606
CONFIDENCE_SCORE = 700

BASE_FOLDER = Path(__file__).resolve().parent.parent
DATA_FOLDER = BASE_FOLDER / "data"


def get_latest_filtered_file():
    """Find the latest filtered RAD51 partner file."""

    files = sorted(
        DATA_FOLDER.glob("RAD51_filtered_partners_*.csv")
    )

    if not files:
        raise FileNotFoundError(
            "No filtered partner CSV found in Assignment1/data."
        )

    return files[-1]


def retrieve_family_network(protein_names):
    """Retrieve STRING interactions among the submitted proteins."""

    url = f"{STRING_API}/json/network"

    parameters = {
        "identifiers": "\r".join(protein_names),
        "species": SPECIES,
        "required_score": CONFIDENCE_SCORE,
        "add_nodes": 0,
        "caller_identity": "bioinformatics_assignment"
    }

    retry_strategy = Retry(
        total=5,
        connect=5,
        read=5,
        status=5,
        backoff_factor=1,
        status_forcelist=[429, 500, 502, 503, 504],
        allowed_methods=["GET", "POST"]
    )

    adapter = HTTPAdapter(max_retries=retry_strategy)

    session = requests.Session()
    session.mount("https://", adapter)

    response = session.post(
        url,
        data=parameters,
        timeout=120
    )

    response.raise_for_status()

    records = response.json()

    if not records:
        raise ValueError(
            "STRING returned no interactions among the 21 proteins."
        )

    dataframe = pd.DataFrame(records)

    dataframe["combined_score"] = pd.to_numeric(
        dataframe["score"]
    )

    # Keep only interactions with a score of at least 0.7.
    dataframe = dataframe[
        dataframe["combined_score"] >= 0.7
    ]

    return dataframe.reset_index(drop=True), records


def main():

    print("Retrieving interactions among the RAD51 family...")

    DATA_FOLDER.mkdir(parents=True, exist_ok=True)

    # Load the 20 previously selected partners.
    filtered_file = get_latest_filtered_file()
    partners = pd.read_csv(filtered_file)

    partner_names = partners["gene_name"].dropna().tolist()

    # Add the original seed protein.
    protein_names = ["RAD51"] + partner_names

    # Remove duplicates while preserving order.
    protein_names = list(dict.fromkeys(protein_names))

    print(f"\nFiltered partner file: {filtered_file.name}")
    print(f"Total proteins submitted: {len(protein_names)}")
    print("\nProteins:")
    print(", ".join(protein_names))

    if len(protein_names) != 21:
        raise ValueError(
            f"Expected 21 proteins, but found {len(protein_names)}."
        )

    network_data, raw_response = retrieve_family_network(
        protein_names
    )

    retrieval_date = datetime.now().strftime("%Y-%m-%d")

    # Save the interaction table.
    csv_file = DATA_FOLDER / (
        f"RAD51_family_network_{retrieval_date}.csv"
    )

    network_data.to_csv(csv_file, index=False)

    # Save the original STRING API response.
    json_file = DATA_FOLDER / (
        f"RAD51_family_network_{retrieval_date}.json"
    )

    with open(json_file, "w", encoding="utf-8") as file:
        json.dump(raw_response, file, indent=4)

    # Save retrieval information.
    metadata = {
        "seed_protein": "RAD51",
        "species": SPECIES,
        "total_proteins": len(protein_names),
        "protein_names": protein_names,
        "required_score": CONFIDENCE_SCORE,
        "retrieval_date": retrieval_date,
        "number_of_interactions": len(network_data)
    }

    metadata_file = DATA_FOLDER / (
        f"RAD51_family_network_metadata_{retrieval_date}.json"
    )

    with open(metadata_file, "w", encoding="utf-8") as file:
        json.dump(metadata, file, indent=4)

    print("\n--------------------------------")
    print("NETWORK RETRIEVAL COMPLETED")
    print("--------------------------------")

    print(f"Proteins submitted: {len(protein_names)}")
    print(f"Interactions retrieved: {len(network_data)}")

    print(f"\nCSV file: {csv_file}")
    print(f"JSON file: {json_file}")
    print(f"Metadata file: {metadata_file}")

    print("\nTop 10 interactions:")

    print(
        network_data[
            ["preferredName_A", "preferredName_B", "combined_score"]
        ].head(10).to_string(index=False)
    )


if __name__ == "__main__":
    main()