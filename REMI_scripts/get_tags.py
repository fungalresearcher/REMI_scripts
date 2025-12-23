#!/usr/bin/env python3
"""
Python3 translation of get_tags.pl

Usage:
    python3 get_tags.py --files DIR --annot ANNOT_FILE --indices INDICES_FILE [--cutoff N]

Produces:
    {files}_positions_separate
    {files}_stats
"""
import argparse
import gzip
import os
import sys

def revcomp(s: str) -> str:
    trans = str.maketrans("ATGCatgc", "TACGtacg")
    return s[::-1].translate(trans).upper()

def get_orient(div1_tag: str, div2_fields: list, div3_fields: list) -> str:
    # div3_fields[1] expected "L" or something else
    # div2_fields[2] expected tag to compare (per original algorithm)
    if len(div3_fields) > 1 and div3_fields[1] == "L":
        return "+" if div1_tag == div2_fields[2].upper() else "-"
    else:
        return "-" if div1_tag == div2_fields[2].upper() else "+"

def open_maybe_gz(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r")

def main():
    parser = argparse.ArgumentParser(description="Translate get_tags.pl -> Python3")
    parser.add_argument('--files', required=True, help="directory that contains the fastq files (zipped or unzipped)")
    parser.add_argument('--annot', required=True, help="annotation lookup table file (tab separated)")
    parser.add_argument('--indices', required=True, help="indices file (tab separated)")
    parser.add_argument('--cutoff', type=int, default=0, help="cutoff for the number of reads; tags with less reads are discarded")
    args = parser.parse_args()

    files_dir = args.files
    annot_file = args.annot
    indices_file = args.indices
    cutoff = args.cutoff

    # Read annotations
    annots = {}   # annots[tag_upper] = { key -> original_line }
    with open(annot_file, "r") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            div = line.split("\t")
            # Expect at least 4 fields (like Perl script)
            # div[0], div[1], div[2], div[3]
            if len(div) < 4:
                continue
            key = f"{div[0]}_{div[1]}"
            tag = div[2].upper()
            annots.setdefault(tag, {})[key] = line
            # also store reverse complement of div[3]
            rc = revcomp(div[3])
            annots.setdefault(rc, {})[key] = line

    # counts: how many annotation entries exist for each tag
    counts = { tag: len(annots[tag]) for tag in annots }

    # Read indices file
    ind = {}    # ind[index_name] = (field2, field3) i.e. the original stored div[2], div[3]
    with open(indices_file, "r") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            div = line.split("\t")
            if len(div) >= 4:
                ind[div[0]] = (div[2], div[3])
            elif len(div) >= 3:
                ind[div[0]] = (div[2], "")
            else:
                ind[div[0]] = ("","")

    # process all fastq files in directory
    try:
        dir_entries = os.listdir(files_dir)
    except Exception as e:
        print(f"cannot open directory {files_dir}: {e}", file=sys.stderr)
        sys.exit(1)

    all_results = {}   # c -> line (string)
    stats = {}         # filename -> stats string
    c = 0

    motifs = ("GATCCGTTGGA", "CATGCGTTGGA")

    for entry in sorted(dir_entries):
        if ".fastq" not in entry:
            continue
        print(entry)
        tags = {}   # counts per tag+index key
        all_reads = 0
        count_reads_with_motif = 0
        count_other = 0
        # open file (gz or not)
        fp = os.path.join(files_dir, entry)
        try:
            fh = open_maybe_gz(fp)
        except Exception as e:
            print(f"cannot open {fp}: {e}", file=sys.stderr)
            continue

        # read FASTQ records (4 lines each)
        while True:
            header = fh.readline()
            if not header:
                break
            seq = fh.readline()
            plus = fh.readline()
            qual = fh.readline()
            if not seq:
                break
            seq = seq.strip()
            all_reads += 1
            seq_up = seq.upper()

            # find motifs (use uppercase)
            dp = seq_up.find(motifs[0])
            nl = seq_up.find(motifs[1])

            if dp != -1 or nl != -1:
                if dp != -1:
                    st = dp
                else:
                    st = nl
                count_reads_with_motif += 1
                # extract tag including GATC or CATG
                # Perl used substr($line,0,$st+4) and insert = substr($line,$st+17,6)
                b = seq_up[0:st+4]   # length st+4
                insert = seq_up[st+17:st+17+6] if len(seq_up) >= st+17+6 else ""
                if 18 <= len(b) <= 20 and insert in ind:
                    dkey = f"{b}_{insert}"
                    tags[dkey] = tags.get(dkey, 0) + 1
            elif seq_up.isalpha() and all(ch in "ACGT" for ch in seq_up):
                count_other += 1
            # else ignore

        fh.close()

        # compute stats and map to annotations
        sample = entry
        sample = sample.replace(".fastq.gz", "").replace(".fastq", "")

        # unique tags count D in perl (number of unique keys)
        unique_tags = len(tags.keys())
        single = 0
        inv = 0
        multiple = 0
        not_found = 0

        for tagkey in sorted(tags.keys()):
            if tags[tagkey] > cutoff:
                div1 = tagkey.split("_", 1)  # [tagseq, index]
                if len(div1) < 2:
                    continue
                tagseq = div1[0]
                idx = div1[1]
                if idx not in ind:
                    # index not known -> treat as no match
                    all_results[c] = f"{tagseq}\t{idx}\t\t\t{tags[tagkey]}\t\t\tno match\t\t{sample}\n"
                    not_found += 1
                    c += 1
                    continue
                div3 = list(ind[idx])  # (div2, div3) as stored
                # div3 currently tuple like (field2, field3)
                div3_list = [div3[0], div3[1]]
                if tagseq in counts and counts[tagseq] == 1:
                    # unique annotation(s) for this tagseq
                    for entry2_key, annot_line in annots.get(tagseq, {}).items():
                        div2 = annot_line.split("\t")
                        orient = get_orient(tagseq, div2, div3_list)
                        all_results[c] = f"{tagseq}\t{idx}\t{div3_list[0]}\t{div3_list[1]}\t{tags[tagkey]}\t{annot_line}\tsingle\t{orient}\t{sample}\n"
                        single += 1
                        c += 1
                elif tagseq in counts and counts[tagseq] > 1:
                    for entry2_key, annot_line in annots.get(tagseq, {}).items():
                        div2 = annot_line.split("\t")
                        orient = get_orient(tagseq, div2, div3_list)
                        # special inverted repeat condition from perl
                        # div2[0] eq "DDB0232429" and position ranges
                        is_inverted = False
                        try:
                            chrom = div2[0]
                            pos = int(div2[1]) if len(div2) > 1 and div2[1].isdigit() else None
                            if chrom == "DDB0232429" and pos is not None:
                                if (2263132 < pos < 3015703) or (3016083 < pos < 3768654):
                                    is_inverted = True
                        except Exception:
                            is_inverted = False
                        if is_inverted:
                            all_results[c] = f"{tagseq}\t{idx}\t{div3_list[0]}\t{div3_list[1]}\t{tags[tagkey]}\t{annot_line}\tinverted repeat\t{orient}\t{sample}\n"
                            inv += 1
                        else:
                            all_results[c] = f"{tagseq}\t{idx}\t{div3_list[0]}\t{div3_list[1]}\t{tags[tagkey]}\t{annot_line}\tmultiple\t{orient}\t{sample}\n"
                            multiple += 1
                        c += 1
                else:
                    # tagseq not in annotations
                    for _ in annots.get(tagseq, {}).keys() or [None]:
                        all_results[c] = f"{tagseq}\t{idx}\t{div3_list[0]}\t{div3_list[1]}\t{tags[tagkey]}\t\t\tno match\t{sample}\n"
                        not_found += 1
                        c += 1

        # save stats for this run
        perc = "{:.2f}".format(count_reads_with_motif / all_reads) if all_reads > 0 else "0.00"
        stats[entry] = f"{all_reads}\t{count_reads_with_motif}\t{perc}\t{single}\t{inv/2}\t{multiple}"

    # write positions file
    out_positions = f"{files_dir}_positions_separate"
    with open(out_positions, "w") as outfh:
        for key in sorted(all_results.keys()):
            outfh.write(all_results[key])

    # write stats file
    out_stats = f"{files_dir}_stats"
    with open(out_stats, "w") as outfh:
        outfh.write("filename\treads\treads_with_tags\tpercentage_reads_with_tags\tunique_tags\ttags_in_inverted_repeat\tnot_unique_tags\n")
        for filename in sorted(stats.keys()):
            outfh.write(f"{filename}\t{stats[filename]}\n")

if __name__ == "__main__":
    main()
