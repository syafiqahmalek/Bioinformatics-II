
import requests
import pandas as pd
import json
from pathlib import Path
from datetime import datetime

STRING_API = "https://string-db.org/api"
SEED_PROTEIN = "RAD51"
SPECIES = 9606
CONFIDENCE_SCORE = 700
PARTNER_LIMIT = 1000


def retrieve_ppi_string(target_protein):
    """Retrieve human STRING interaction partners."""

    url = f"{STRING_API}/json/interaction_partners"

    parameters = {
        "identifiers": target_protein,
        "species": SPECIES,
        "required_score": CONFIDENCE_SCORE,
        "limit": PARTNER_LIMIT,
        "caller_identity": "bioinformatics_assignment"
    }

    response = requests.get(
        url,
        params=parameters,
        timeout=60
    )

    response.raise_for_status()

    records = response.json()

    if not records:
        raise ValueError(
            f"STRING returned no interaction partners for {target_protein}."
        )

    dataframe = pd.DataFrame(records)

    dataframe["combined_score"] = pd.to_numeric(
        dataframe["score"]
    )

    dataframe = dataframe[
        dataframe["combined_score"] >= 0.7
    ]

    dataframe = dataframe.sort_values(
        by="combined_score",
        ascending=False
    )

    return dataframe.reset_index(drop=True), records


def main():

    print("Retrieving RAD51 interaction partners from STRING...")

    ppi_data, raw_response = retrieve_ppi_string(SEED_PROTEIN)

    data_folder = Path(__file__).resolve().parent.parent / "data"
    data_folder.mkdir(exist_ok=True)

    retrieval_date = datetime.now().strftime("%Y-%m-%d")

    # Save filtered interaction table.
    csv_file = data_folder / (
        f"RAD51_PPI_{retrieval_date}.csv"
    )

    ppi_data.to_csv(csv_file, index=False)

    # Save original STRING API response.
    json_file = data_folder / (
        f"RAD51_PPI_{retrieval_date}.json"
    )

    with open(json_file, "w", encoding="utf-8") as file:
        json.dump(raw_response, file, indent=4)

    print("\nRetrieval successful!")
    print(f"Total interaction partners: {len(ppi_data)}")
    print(f"CSV file: {csv_file}")
    print(f"JSON file: {json_file}")

    print("\nTop 10 interaction partners:")

    print(
        ppi_data[
            ["preferredName_B", "combined_score"]
        ].head(10).to_string(index=False)
    )


if __name__ == "__main__":
    main()