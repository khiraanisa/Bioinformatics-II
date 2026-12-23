import requests
import pandas as pd
import time
import json
import os

SEED_PROTEIN = "CDK2"
SPECIES_IDS = [9606, 10090, 10116, 9913, 9031, 8355, 7955, 7227]

def retrieve_ppi_string(target_protein):
    """Task 1.1: Retrieve initial STRING partners."""
    url = "https://string-db.org/api/json/interaction_partners"
    params = {"identifiers": target_protein, "species": 9606, "required_score": 700, "limit": 100, "caller_identity": "assignment_app"}
    res = requests.get(url, params=params)
    time.sleep(1)
    return pd.DataFrame(res.json()).sort_values(by="score", ascending=False)

def get_valid_partners():
    """Task 1.2: Filter down to 20 valid partners."""
    df = retrieve_ppi_string(SEED_PROTEIN)
    valid_partners = []
    
    for _, row in df.iterrows():
        gene = row['preferredName_B']
        url = "https://rest.uniprot.org/uniprotkb/search"
        params = {"query": f"gene:{gene} AND reviewed:true", "format": "json", "size": 500}
        res = requests.get(url, params=params)
        time.sleep(1)
        
        if res.status_code != 200: continue
        results = res.json().get('results', [])
        
        species_found = set()
        human_length = None
        
        for entry in results:
            taxid = entry.get('organism', {}).get('taxonId')
            if taxid in SPECIES_IDS:
                species_found.add(taxid)
                if taxid == 9606:
                    human_length = entry.get('sequence', {}).get('length')
        
        if len(species_found) >= 3 and human_length is not None and human_length <= 1000:
            valid_partners.append(gene)
            print(f"Kept: {gene}")
        
        if len(valid_partners) == 20: break
            
    return valid_partners

def fetch_family_sequences(proteins):
    """Task 1.3: Fetch reviewed sequences for the 8 species."""
    families = {}
    for p in proteins:
        url = "https://rest.uniprot.org/uniprotkb/search"
        params = {"query": f"gene:{p} AND reviewed:true", "format": "fasta", "size": 500}
        res = requests.get(url, params=params)
        time.sleep(1)
        if res.status_code == 200:
            families[p] = res.text
    return families

def fetch_network(proteins):
    """Task 1.4: Fetch interactions among the 21 proteins."""
    ids = "%0d".join(proteins)
    url = "https://string-db.org/api/json/network"
    params = {"identifiers": ids, "species": 9606, "required_score": 700, "caller_identity": "assignment_app"}
    res = requests.get(url, params=params)
    time.sleep(1)
    return pd.DataFrame(res.json())

if __name__ == "__main__":
    os.makedirs("data", exist_ok=True)
    print("Fetching partners...")
    partners = get_valid_partners()
    all_proteins = [SEED_PROTEIN] + partners
    
    print("Fetching sequences...")
    families = fetch_family_sequences(all_proteins)
    
    print("Fetching network...")
    network_df = fetch_network(all_proteins)
    
    print("Saving to disk...")
    with open("data/families.json", "w") as f: json.dump(families, f)
    network_df.to_csv("data/network.csv", index=False)
    
    ppi_df = retrieve_ppi_string(SEED_PROTEIN)
    ppi_df.to_csv("data/ppi_partners.csv", index=False)
    
    print("Done! Data saved in /data folder.")