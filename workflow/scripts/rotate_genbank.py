import argparse
from Bio import SeqIO
from Bio.SeqFeature import CompoundLocation, SeqFeature, FeatureLocation
from naming import set_genbank_identity, warn, write_genbank

# Strand of the start gene after rotation, so all assemblies of a sample have the same
# orientation. Plastomes usually have psbA on the reverse strand, next to the start.
START_GENE_STRAND = {"mito": 1, "chloro": -1}


def parse_arguments():
    parser = argparse.ArgumentParser(
        description="Rotate a GenBank file to start at a specified gene."
    )
    parser.add_argument(
        "--start_gene", type=str, help="Name of the gene to set as the starting point"
    )
    parser.add_argument(
        "--organelle", type=str, help="Type of organelle (e.g., 'mito', 'chloro')"
    )
    parser.add_argument("--input", help="GenBank file to rotate", required=True)
    parser.add_argument("--output", help="Rotated GenBank file", required=True)
    parser.add_argument("--name", help="LOCUS name of the rotated GenBank file")
    parser.add_argument("--definition", help="DEFINITION of the rotated GenBank file")

    return parser.parse_args()


def find_start_feature(record, start_gene, organelle):
    if organelle == "mito":
        for feature in record.features:
            if feature.type == "rRNA" and "product" in feature.qualifiers:
                if start_gene in feature.qualifiers["product"]:
                    return feature

        raise ValueError(f"Product '{start_gene}' not found in the GenBank file.")

    for feature in record.features:
        if feature.type == "gene" and "gene" in feature.qualifiers:
            if start_gene in feature.qualifiers["gene"]:
                return feature

    raise ValueError(f"Gene '{start_gene}' not found in the GenBank file.")


def orient_record(record, start_gene, organelle):
    """Reverse complement the record if the start gene is on the other strand."""
    strand = find_start_feature(record, start_gene, organelle).location.strand
    if strand is None or strand == START_GENE_STRAND[organelle]:
        return record

    return record.reverse_complement(
        id=True, name=True, description=True, features=True, annotations=True, dbxrefs=True
    )


def rotate_genbank(input_file, output_file, start_gene, organelle, name=None, definition=None):
    # Parse the GenBank file
    record = orient_record(SeqIO.read(input_file, "genbank"), start_gene, organelle)

    # Locate the start position using the start_gene
    start_pos = find_start_feature(record, start_gene, organelle).location.start

    # Rotate the sequence
    sequence = record.seq
    rotated_sequence = sequence[start_pos:] + sequence[:start_pos]
    record.seq = rotated_sequence

    # Update feature locations
    new_features = []
    seq_length = len(sequence)

    def rotate_part(part):
        """Locations of a part in the rotated sequence, in transcription order: one, or two when the
        part crosses the new origin (as the LSC of Plasnotator, which starts before psbA)."""
        length = int(part.end) - int(part.start)
        if length >= seq_length:
            # The whole sequence, as the source feature
            return [FeatureLocation(0, seq_length, strand=part.strand)]
        new_start = (int(part.start) - start_pos) % seq_length
        new_end = new_start + length
        if new_end <= seq_length:
            return [FeatureLocation(new_start, new_end, strand=part.strand)]
        pieces = [
            FeatureLocation(new_start, seq_length, strand=part.strand),
            FeatureLocation(0, new_end - seq_length, strand=part.strand),
        ]
        return pieces[::-1] if part.strand == -1 else pieces

    def adjacent(previous, part):
        """Whether part continues previous without a gap, as the two parts of a feature that crossed the old origin."""
        if part.strand != previous.strand:
            return False
        if part.strand == -1:
            return part.end == previous.start
        return part.start == previous.end

    def adjust_location(location):
        """The location of a feature (one part or a join of parts) in the rotated sequence."""
        parts = []
        for piece in (piece for part in location.parts for piece in rotate_part(part)):
            if parts and adjacent(parts[-1], piece):
                previous = parts.pop()
                piece = FeatureLocation(
                    min(previous.start, piece.start), max(previous.end, piece.end), strand=piece.strand
                )
            parts.append(piece)
        return parts[0] if len(parts) == 1 else CompoundLocation(parts)

    for feature in record.features:
        new_location = adjust_location(feature.location)
        new_features.append(
            SeqFeature(
                location=new_location, type=feature.type, qualifiers=feature.qualifiers
            )
        )

    # Replace the features with updated ones
    record.features = new_features

    if name:
        set_genbank_identity(record, name, definition or record.description)

    # Write the rotated sequence to a new GenBank file
    write_genbank(record, output_file)


if __name__ == "__main__":
    args = parse_arguments()

    try:
        rotate_genbank(
            input_file=args.input,
            output_file=args.output,
            start_gene=args.start_gene,
            organelle=args.organelle,
            name=args.name,
            definition=args.definition,
        )
    except Exception as e:
        warn(f"Could not rotate {args.input}: {e}")
