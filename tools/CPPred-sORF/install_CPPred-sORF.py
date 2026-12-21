import requests
import tarfile

url = "http://www.rnabinding.com/CPPred-sORF/CPPred-sORF/CPPred-sORF.tar.gz"
archive = "CPPred-sORF.tar.gz"

# Download the archive
with requests.get(url, stream=True) as response:
    response.raise_for_status()
    with open(archive, "wb") as file:
        for chunk in response.iter_content(chunk_size=8192):
            if chunk:
                file.write(chunk)

# Extract the archive
with tarfile.open(archive, "r:gz") as tar:
    tar.extractall()

print("Download and extraction completed successfully.")