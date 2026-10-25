# Duckweed PacBio mock community

Full-length 16S rRNA gene (27F / 1492R) of a ZymoBIOMICS-based mock community, PacBio Sequel, 4 replicates, from
Bunyoo et al. 2026, *PeerJ* 14:e20648 (doi:10.7717/peerj.20648).

| Run | BioProject | Instrument | File | MD5 |
|---|---|---|---|---|
| SRR26046121 | PRJNA1016047 | PacBio Sequel | `SRR26046121/SRR26046121.fastq.gz` | `93d5dafe99c21546aab99627ed8d53a5` |
| SRR26046122 | PRJNA1016047 | PacBio Sequel | `SRR26046122/SRR26046122.fastq.gz` | `cd806e807016aa738f32da8fe3417864` |
| SRR26046123 | PRJNA1016047 | PacBio Sequel | `SRR26046123/SRR26046123.fastq.gz` | `fbdd7b4b823794e919036fb75c8fdbda` |
| SRR26046124 | PRJNA1016047 | PacBio Sequel | `SRR26046124/SRR26046124.fastq.gz` | `526d8cacd8068336197d5b5a61b3c5c8` |

The files are the ENA `*_subreads.fastq.gz` of each run, unchanged (same MD5 as ENA), renamed to `<run>.fastq.gz`.
Check them with `md5sum -c MD5SUMS`. To fetch them again from ENA:

```bash
for r in SRR26046121 SRR26046122 SRR26046123 SRR26046124; do
  mkdir -p "$r"
  curl -fL -o "$r/$r.fastq.gz" "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR260/0${r: -2}/$r/${r}_subreads.fastq.gz"
done
md5sum -c MD5SUMS
```

Mock reference (truth layer): `../references/duckweed_reference.fasta`.
Run the benchmark on these data: `reproduce/run_duckweed.sh`.
