import csv
import sys
import argparse
import pandas as pd


def detect_delimiter(file_path, num_bytes=1024):
    """
    Detects the delimiter of a CSV/TSV file
    by reading the first few bytes.

    Args:
        file_path (str): The path to the file.
        num_bytes (int): Number of bytes to analyze.

    Returns:
        str: The detected delimiter (e.g., ',', '\t'), or None if not found.
    """
    try:
        with open(file_path, 'r', encoding='utf-8') as f:
            # Read a sample of the file
            sample = f.read(num_bytes)

            # Use Sniffer to guess the CSV "dialect"
            sniffer = csv.Sniffer()
            dialect = sniffer.sniff(sample)

            return dialect.delimiter
    except Exception as e:
        print(f"Error detecting delimiter: {e}")
        return None

REQUIRED_MAP = {
    "chr": "seqname",
    "orf_name": "source",
    "start": "start",
    "end": "end",
    "strand": "strand",
}

ATTRIBUTE_KEYS_IN_ORDER = [
    "gene_id",
    "transcript_id",
    "orf_id",
    "orf_biotype",
    "gene_biotype",
]

def get_row(df,i):
    row = {
      "gene_id": df.iloc[i]['gene_id'] if 'gene_id' in df.columns else df.iloc[i]['Gene_id'],
      "transcript_id":df.iloc[i]['transcript_id'] if 'transcript_id' in df.columns else df.iloc[i]['Transcript_id'],
      "orf_id":df.iloc[i]['orf_id'] if 'orf_id' in df.columns else df.iloc[i]['Orf_id'],
      "orf_biotype":df.iloc[i]['orf_biotype'] if 'orf_biotype' in df.columns else df.iloc[i]['Orf_biotype'],
      "gene_biotype":df.iloc[i]['gene_biotype'] if 'gene_biotype' in df.columns else df.iloc[i]['Gene_biotype']
    }
    return row

def sanitize_attr_value(value: str) -> str:
    """Cleans and escapes an attribute value for GTF."""
    if value is None:
        return ""
    v = str(value).strip().replace("\n", " ").replace("\r", " ")
    v = v.replace('"', r'\"')
    return v

def build_attributes(row: dict) -> str:
    """Builds the 'attributes' column in GTF format."""
    parts = []
    for key in ATTRIBUTE_KEYS_IN_ORDER:
        if key in row and row[key] not in (None, "", "."):
            val = sanitize_attr_value(row[key])
            parts.append(f'{key} "{val}";')

    return " ".join(parts)

def warn(msg: str):
    print(f"[warning] {msg}", file=sys.stderr)

def main():
    parser = argparse.ArgumentParser(
        description="Converts a TSV (\\t) to GTF with standardized columns."
    )
    parser.add_argument("input_tsv", help="Path to the input .tsv file")
    parser.add_argument("output_gtf", help="Path to the output .gtf file")
    parser.add_argument(
        "--no-header",
        action="store_true",
        help="Use this flag if the TSV has no header. The expected order is: chr, orf_name, orf, start, end, strand, [attributes...]."
    )
    args = parser.parse_args()

    # Open TSV for reading

    #detect if it's a csv or tsv
    # delimitador = detect_delimiter(args.input_tsv)

    df = pd.read_csv(args.input_tsv,sep='\t')

    if ',' in list(df.columns)[0]:
      df = pd.read_csv(args.input_tsv,sep=',')

    df.rename(columns={"Chr":'chr', "Orf_name":"orf_name", "Orf":"orf", "Start":"start", "End":"end", "Strand":"strand"},inplace=True)

    missing = [c for c in REQUIRED_MAP.keys() if c.lower() not in [x.lower() for x in df.columns]]

    if missing:
        sys.exit(
            "Error: the TSV does not contain the required columns: "
            + ", ".join(missing)
            + "\nHint: check the header or use --no-header with the expected order."
        )

    # Write GTF
    with open(args.output_gtf, "w", encoding="utf-8", newline="") as fout:
        writer = csv.writer(fout, delimiter="\t", lineterminator="\n")

        for i in range(len(df)):
            try:
                seqname = df.iloc[i]['chr'] if 'chr' in df.columns else df.iloc[i]['chr']

                source = df.iloc[i]['orf_name'] if 'orf_name' in df.columns else df.iloc[i]['Orf_name']
                feature = "orf"  # fixed
                # start/end as integers; if inverted, corrects
                raw_start = df.iloc[i]['start'] if 'start' in df.columns else df.iloc[i]['Start']
                raw_end = df.iloc[i]['end'] if 'end' in df.columns else df.iloc[i]['End']

                if raw_start in ("", None) or raw_end in ("", None):
                    warn(f"Line {i}: empty start/end. Line ignored.")
                    continue
                # for raw_start,raw_end in zip(raw_start.split(';'),raw_end.split(';')):
                # Adding if to ignore multiple start and ends
                if ';' in raw_start or ';' in raw_end:
                    warn(f"Line {i}: Multiple start and/or ends. Line ignored")
                    continue

                start = int(str(raw_start).strip())
                end = int(str(raw_end).strip())

                if start > end:
                    warn(f"Line {i}: start({start}) > end({end}); swapping values.")
                    start, end = end, start

                score = "0"   # fixed
                strand = df.iloc[i]['strand'] if 'strand' in df.columns else df.iloc[i]['Strand']
                phase = "0"   # fixed

                row = get_row(df,i)
                attributes = build_attributes(row)

                gtf_row = [
                    seqname,
                    source,
                    feature,
                    str(start),
                    str(end),
                    score,
                    strand,
                    phase,
                    attributes
                ]
                writer.writerow(gtf_row)

            except ValueError as e:
                warn(f"Line {i}: error converting start/end to integer ({e}). Line ignored.")
            except Exception as e:
                warn(f"Line {i}: unexpected error: {e}. Line ignored.")

if __name__ == "__main__":
    main()
