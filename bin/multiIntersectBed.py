#!/usr/bin/env python3

import argparse
import glob
import os
from collections import defaultdict
import gzip

def main():

    parser = argparse.ArgumentParser(
        description="Calculate genomic intervals and number of BED files overlapping each interval."
    )

    parser.add_argument(
        "-i", "--input",
        required=True,
        help="directory containing BED files"
    )

    parser.add_argument(
        "-o", "--output",
        required=True,
        help="output BED filename"
    )

    args = parser.parse_args()

    bed_files = sorted(
        glob.glob(os.path.join(args.input, "*.bed")) + glob.glob(os.path.join(args.input, "*.bed.gz"))
    )

    if not bed_files:
        parser.error("No BED files found in input directory.")

    print(f"Processing {len(bed_files)} BED files...")

    bed_files = sorted(bed_files)

    events = defaultdict(list)

    # Read BED files
    for file_id, filename in enumerate(bed_files):

        open_func = gzip.open if filename.endswith(".gz") else open

        intervals = defaultdict(list)

        with open_func(filename, "rt") as f:
            for line in f:

                if not line.strip() or line.startswith("#") or "start" in line.lower().split():
                    continue

                fields = line.split()

                chrom = fields[0]
                start = int(fields[1])
                end = int(fields[2])

                intervals[chrom].append((start, end))

        # Merge overlapping intervals within each file
        for chrom, regions in intervals.items():

            regions.sort()
            merged = []

            for start, end in regions:

                if merged and start <= merged[-1][1]:

                    merged[-1] = (
                        merged[-1][0],
                        max(merged[-1][1], end)
                    )

                else:
                    merged.append((start, end))

            for start, end in merged:
                events[chrom].append((start, file_id, 1))
                events[chrom].append((end, file_id, -1))

    # Calculate overlaps
    print("Calculating genomic intersections...")

    with open(args.output, "w") as out:

        total = 0

        for chrom in sorted(events):

            chrom_events = sorted(events[chrom])

            active = set()
            previous = None
            i = 0

            while i < len(chrom_events):

                pos = chrom_events[i][0]

                if previous is not None and pos > previous and active:

                    out.write(
                        f"{chrom}\t{previous}\t{pos}\t{len(active)}\n"
                    )

                    total += 1

                # Process all events at this coordinate
                while (
                    i < len(chrom_events)
                    and chrom_events[i][0] == pos
                ):

                    _, file_id, change = chrom_events[i]

                    if change == -1:
                        active.discard(file_id)
                    else:
                        active.add(file_id)

                    i += 1

                previous = pos

    print(f"Finished! {total} intervals written to {args.output}")


if __name__ == "__main__":
    main()