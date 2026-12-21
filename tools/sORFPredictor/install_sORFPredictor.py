import requests
import tarfile

url = "http://gepa.org.cn/codingCapacity/sORFPredictor.tar.gz"
archive = "sORFPredictor.tar.gz"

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