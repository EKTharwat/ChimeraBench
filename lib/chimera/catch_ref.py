#!/usr/bin/env python3
"""CATCh_ref, final configuration of the benchmark (Pieter_Comments/Scripts/catch_swap_mslayer_nopintail.py):
CATCh.pl's UCHIME + DECIPHER results, the ChimeraSlayer feature taken from mothur chimera.slayer (reference mode,
scored exactly as CATCh.pl does), Pintail neutralised (0), then WEKA SMOreg with CATCh's Reference.model, cutoff 0.62.

Usage: catch_ref.py <names> <Uchime_Result> <Decipher_Result> <mothur .slayer.chimeras> <CATCh bundle dir> <out_prefix>
Writes <out_prefix>.arff, <out_prefix>.arff.Final (WEKA), <out_prefix>.Final_Result (SeqID, score, YN), <out_prefix>.accnos
"""
import re, subprocess, sys

CUTOFF = 0.62
FINAL_RE = re.compile(r'^\s*\d+\s+0\s+([0-9]*\.?[0-9]+)\s+[0-9]*\.?[0-9]*')


def parse_slayer_file(path):
    """{ASV: 'call,score'} using CATCh.pl's scoring (catch_swap_mothur_slayer.parse_slayer_file)."""
    out = {}
    with open(path) as fh:
        fh.readline()
        for line in fh:
            line = line.rstrip('\n')
            if not line:
                continue
            parts = line.split('\t')
            name = parts[0]
            if (line.endswith('\tno') and len(parts) <= 2) or len(parts) < 9:
                out[name] = '0,0'
                continue
            flag = parts[9] if len(parts) > 9 else None
            num_1 = float(parts[5]); num_1 = 100 - num_1 if num_1 < 50 else num_1
            num_2 = float(parts[8]); num_2 = 100 - num_2 if num_2 < 50 else num_2
            out[name] = f"{'1' if flag == 'yes' else '0'},{(num_1 + num_2) / 2}"
    return out


def main(names_f, uc_f, de_f, slayer_f, catch_dir, prefix):
    order = [l.split('\t')[0] for l in open(names_f)]
    UC = [l.strip() for l in open(uc_f)]
    DE = [l.strip() for l in open(de_f)]
    if not len(UC) == len(DE) == len(order):
        sys.exit(f"length mismatch: Uchime={len(UC)} Decipher={len(DE)} names={len(order)}")
    cs = parse_slayer_file(slayer_f)
    CS = [cs.get(a, '0,0') for a in order]
    arff = f"{prefix}.arff"
    with open(arff, 'w') as fh:
        fh.write("@relation sirnahabal\n\n@attribute Uchime_score numeric\n@attribute Uchime_Result numeric\n"
                 "@attribute CS_Result numeric\n@attribute CS_Score1 numeric\n@attribute Pintail_Score numeric\n"
                 "@attribute Pintail_sdv numeric\n@attribute Pintail_Result numeric\n"
                 "@attribute DECIPHER_Result numeric\n@attribute Actual_Result numeric\n\n@data\n")
        fh.writelines(f"{UC[i]},{CS[i]},0,0,0,{DE[i]},0\n" for i in range(len(order)))
    with open(f"{arff}.Final", 'w') as fo:
        subprocess.run(["java", "-Xmx1000M", "-classpath", f"{catch_dir}/weka.jar", "weka.classifiers.functions.SMOreg",
                        "-l", f"{catch_dir}/Reference.model", "-T", arff, "-p", "0"], stdout=fo, check=True)
    calls = {}
    for i, line in enumerate(open(f"{arff}.Final").readlines()[5:]):
        m = FINAL_RE.match(line)
        if m and i < len(order):
            calls[order[i]] = float(m.group(1))
    if len(calls) != len(order):
        sys.exit(f"WEKA predicted {len(calls)} of {len(order)} sequences")
    with open(f"{prefix}.Final_Result", 'w') as fr, open(f"{prefix}.accnos", 'w') as fa:
        fr.write("SeqID\tScore\tYN\n")
        for a in order:
            yn = 'Chimeric' if calls[a] > CUTOFF else 'Non-chimeric'
            fr.write(f"{a}\t{calls[a]}\t{yn}\n")
            if yn == 'Chimeric':
                fa.write(f"{a}\n")


if __name__ == "__main__":
    main(*sys.argv[1:7])
