import urllib.request
import zipfile
import os
import shutil

url = "https://github.com/xiaofengsong/csORF-finder/archive/refs/heads/master.zip"

zip_file = "csORF-finder.zip"
extracted_folder = "csORF-finder-main"
target_folder = "csORF-finder"

print("Downloading repository...")
urllib.request.urlretrieve(url, zip_file)

print("Extracting files...")
with zipfile.ZipFile(zip_file, "r") as zip_ref:
    zip_ref.extractall(".")

# Rename the extracted folder
if os.path.exists(target_folder):
    shutil.rmtree(target_folder)

os.rename(extracted_folder, target_folder)

# Optional: remove the ZIP file
os.remove(zip_file)

print(f"Repository downloaded and renamed to '{target_folder}'.")