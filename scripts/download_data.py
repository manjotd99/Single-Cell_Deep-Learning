import urllib.request
from pathlib import Path

accession = "GSE131907"

base_url = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/"
    f"GSE131nnn/{accession}/suppl/"
)

files = [
    "GSE131907_Lung_Cancer_raw_UMI_matrix.txt.gz",
    "GSE131907_Lung_Cancer_cell_annotation.txt.gz"
]

data_dir = Path("data")
data_dir.mkdir(exist_ok=True)

for filename in files:
    destination = data_dir / filename

    if destination.exists():
        print(f"Already downloaded: {filename}")
        continue

    print(f"Downloading {filename}...")

    urllib.request.urlretrieve(
        base_url + filename,
        destination
    )

    print(f"Completed: {filename}")

print("Download complete!")