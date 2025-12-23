#!/usr/bin/env python3
import sys
from collections import defaultdict

def get_field(fields, idx):
    return fields[idx] if idx < len(fields) else ''

def nested_count(d):
    return sum(len(v) for v in d.values())

def filter_multiple(one, mult):
    filtered = defaultdict(dict)
    for entry in sorted(one.keys()):
        if entry in mult:
            for entry1 in sorted(one[entry].keys()):
                for entry2 in sorted(mult[entry].keys()):
                    div = mult[entry][entry2].split('\t')
                    div1 = one[entry][entry1].split('\t')
                    if get_field(div, 12) == get_field(div1, 12) or get_field(div, 14) == get_field(div1, 14):
                        filtered[entry][entry2] = mult[entry][entry2]
    return filtered

def main():
    if len(sys.argv) < 2:
        print("Usage: sudoku.py <input_file>", file=sys.stderr)
        sys.exit(1)

    file_path = sys.argv[1]

    all_dict = defaultdict(dict)
    one = defaultdict(dict)
    mult = defaultdict(dict)

    with open(file_path, 'r') as fh:
        for line in fh:
            line = line.rstrip('\n')
            if line == '':
                continue
            div = line.split('\t')
            key0 = get_field(div, 0)
            key4 = get_field(div, 4)
            all_dict[key0][key4] = line
            # numeric compare like Perl's > 1
            try:
                count3 = int(get_field(div, 3)) if get_field(div, 3) != '' else 0
            except ValueError:
                count3 = 0
            if count3 > 1:
                mult[key0][key4] = line
            else:
                one[key0][key4] = line

    filtered = filter_multiple(one, mult)
    count = nested_count(filtered)

    count1 = nested_count(one)
    count2 = nested_count(mult)
    count3 = nested_count(all_dict)

    if count1 == 0:
        for entry in sorted(all_dict.keys()):
            for entry1 in sorted(all_dict[entry].keys()):
                line = all_dict[entry][entry1]
                if line != "":
                    div = line.split('\t')
                    print(f"{line}\t{get_field(div,3)}")
    else:
        while count > 0:
            pos = defaultdict(int)
            # remove filtered entries from all_dict
            for entry in sorted(filtered.keys()):
                for entry1 in sorted(filtered[entry].keys()):
                    if entry1 in all_dict.get(entry, {}):
                        del all_dict[entry][entry1]
            # compute pos counts over div[4]
            for entry in sorted(all_dict.keys()):
                for entry1 in sorted(all_dict[entry].keys()):
                    div = all_dict[entry][entry1].split('\t')
                    key4 = get_field(div, 4)
                    pos[key4] += 1
            # rebuild one and mult
            mult.clear()
            one.clear()
            for entry in sorted(all_dict.keys()):
                for entry1 in sorted(all_dict[entry].keys()):
                    line = all_dict[entry][entry1]
                    div = line.split('\t')
                    key4 = get_field(div, 4)
                    if pos.get(key4, 0) > 1:
                        mult[entry][key4] = line
                    else:
                        one[entry][key4] = line
            filtered = filter_multiple(one, mult)
            count = nested_count(filtered)
            count1 = nested_count(one)
            count2 = nested_count(mult)
            count3 = nested_count(all_dict)

        # final print with pos counts
        for entry in sorted(all_dict.keys()):
            for entry1 in sorted(all_dict[entry].keys()):
                line = all_dict[entry][entry1]
                if line != "":
                    print(f"{line}\t{pos.get(entry1,0)}")

if __name__ == "__main__":
