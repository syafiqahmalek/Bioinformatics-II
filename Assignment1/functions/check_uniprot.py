
import pandas as pd
import requests
from pathlib import Path

DATA_FOLDER = Path(__file__).resolve().parent.parent / "data"

ppi_files = sorted(DATA_FOLDER.glob("RAD51_PPI_*.csv"))

if not ppi_files:
    raise FileNotFoundError("Original RAD51 PPI file not found.")

ppi = pd.read_csv(ppi_files[-1])

print("STRING partner names:")
print(ppi["preferredName_B"].head(5).to_list())

print("\nTesting UniProt searches...\n")

for gene in ppi["preferredName_B"].head(5):

    url = "https://rest.uniprot.org/uniprotkb/search"

    params = {
        "query": f"gene_exact:{gene} AND organism_id:9606 AND reviewed:true",
        "format": "json",
        "size": 5
    }

    response = requests.get(url, params=params, timeout=60)

    print(f"Gene: {gene}")
    print(f"HTTP status: {response.status_code}")

    if response.ok:
        results = response.json().get("results", [])
        print(f"UniProt results: {len(results)}")

        for protein in results[:2]:
            print(
                protein.get("primaryAccession"),
                protein.get("genes", [])
            )
    else:
        print(response.text[:300])

    print("-" * 40)