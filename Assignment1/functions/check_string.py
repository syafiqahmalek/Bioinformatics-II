
import requests

url = "https://string-db.org/api/json/interaction_partners"

params = {
    "identifiers": "RAD51",
    "species": 9606,
    "required_score": 700,
    "caller_identity": "bioinformatics_assignment"
}

response = requests.get(url, params=params, timeout=60)

print("HTTP status:", response.status_code)
print("Response URL:", response.url)
print("Response preview:")
print(response.text[:2000])

if response.ok:
    data = response.json()
    print("\nNumber of interaction records:", len(data))

    if data:
        print("\nFirst interaction:")
        print(data[0])