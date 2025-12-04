import csv
import time
from functools import partial
from itertools import islice
from pathlib import Path
from typing import Iterator, Optional

from Bio import Entrez, SeqIO
from Bio.SeqRecord import SeqRecord
from tqdm import tqdm

# Explicitly set timeout to prevent hanging
Entrez.urlopen = partial(Entrez.urlopen, timeout=5)


def iter_ids(search_term: str, start_index: int = 0) -> Iterator[str]:
    """Search the protein database and return records from the given position onwards"""
    total_records: Optional[int] = None

    while total_records is None or start_index < total_records:
        with Entrez.esearch(
            "protein", term=search_term, retstart=start_index
        ) as handle:
            resp = Entrez.read(handle)

        yield from resp["IdList"]

        total_records = int(resp["Count"])
        start_index += len(resp["IdList"])


def iter_records(ids: Iterator[str], batch_size: int = 199) -> Iterator[SeqRecord]:
    """Download FASTA records for the given IDs."""

    while len(batch_ids := list(islice(ids, batch_size))) == batch_size:
        with Entrez.efetch(
            "protein", id=batch_ids, rettype="fasta", retmode="text"
        ) as handle:
            records = list(SeqIO.parse(handle, format="fasta"))

        yield from records


def download_records(
    output: Path, search_term: str, start_index: int = 0, mode="a"
) -> None:
    """
    Search the protein database and save the results to a csv.
    Continues uninterrupted until all records are saved.
    """
    output.parent.mkdir(parents=True, exist_ok=True)

    with open(output, mode, newline="") as f:
        # Create CSV & headers
        columns = ["id", "description", "seq"]
        writer = csv.DictWriter(f, fieldnames=columns, lineterminator="\n")

        if mode == "w":
            writer.writeheader()

        progress_bar = tqdm(initial=start_index)
        while True:
            try:
                ids = iter_ids(search_term, start_index)
                records = iter_records(ids)

                for search_index, record in enumerate(records, start=start_index):
                    writer.writerow(
                        {
                            "id": record.id,
                            "description": record.description,
                            "seq": record.seq,
                        }
                    )

                    progress_bar.update()

                progress_bar.close()

            except Exception as e:
                # Something went wrong, wait a bit and start again from where we left off
                print("Error encountered:", repr(e))
                time.sleep(10)


def main():
    import os

    Entrez.email = os.environ["EMAIL"]

    download_records(Path("proteins.csv"), "Nematoda[Orgn]", start_index=426088)


if __name__ == "__main__":
    main()
