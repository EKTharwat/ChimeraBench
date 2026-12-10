# vsearch 2.17.1 (the benchmark's binary)

`vsearch` is the Linux x86-64 binary of vsearch v2.17.1 that the benchmark used for VSEARCH, VSEARCH_ref and the
truth-correction searches (md5 bbcbe9d795b9267fea6871246d4b7f70, dated 2021-08-24, official release build).
`install.sh` links it into the conda environment as `vsearch`.

It is bundled because no public build reproduces it: the v2.17.1 binary now offered on the vsearch release page
(md5 b52abd71414f091566261060add8acd2), conda's 2.17.1 (which does not install next to R 4.5) and vsearch 2.30.6 call
1-7 more VSEARCH_ref chimeras per mock-4/5 sample than the benchmark (e.g. 169 instead of 162 in HMPMockV1.1.Even1).
On the Duckweed data all builds agree.

vsearch: Rognes T, Flouri T, Nichols B, Quince C, Mahe F (2016) PeerJ 4:e2584. https://github.com/torognes/vsearch
License: dual GPL-3.0 / BSD 2-Clause (`LICENSE.txt`); source of this version: https://github.com/torognes/vsearch/tree/v2.17.1
