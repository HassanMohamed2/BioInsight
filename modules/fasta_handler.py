
from Bio import SeqIO
from io import StringIO


def read_fasta(uploaded_file):
    """
    Read FASTA sequences from an uploaded file.
    """

    try:
        content = uploaded_file.getvalue().decode("utf-8")

        if not content.strip():
            return None, "The uploaded FASTA file is empty."

        records = list(
            SeqIO.parse(StringIO(content), "fasta")
        )

        if not records:
            return None, "No valid FASTA records were found."

        sequences = []

        for record in records:

            sequence = str(record.seq).upper()

            sequences.append({
                "id": record.id,
                "description": record.description,
                "sequence": sequence,
                "length": len(sequence)
            })

        return sequences, None

    except UnicodeDecodeError:
        return None, "The file must be a valid UTF-8 text file."

    except Exception as error:
        return None, f"Error reading FASTA file: {error}"
