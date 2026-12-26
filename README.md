# GeneCraft

GeneCraft is a Shiny R based application that integrates codon optimization and overlapping primer design for de novo gene synthesis.

GeneCraft adapts a coding sequence to one or more host organisms by raising its codon adaptation index (CAI) toward a target value, with optional protection of restriction sites and two codon selection modes (best codon and weighted). Results include a codon-aware alignment, a protein check and, for multiple hosts, a dendrogram of divergence between the input and optimized sequences. GeneCraft also designs a chain of overlapping inner primers and a pair of outer primers for PCR-based gene assembly, with separate melting temperature targets and quality-control checks (GC clamp, GC ratio and self-complementarity).

Codon usage tables were taken live from the [Kazusa Codon Usage Database](https://www.kazusa.or.jp/codon/) by NCBI taxonomy ID. CAI was calculated following Sharp and Li (1987), with codon weights relative to the most frequent synonymous codon. Melting temperatures were calculated with nearest-neighbor thermodynamics, and primer quality-control metrics follow openPrimeR (Kreer et al., 2020). A step-by-step tutorial with a worked example is available on the Tutorial page of the application.


## Citation

(Manuscript in preparation.)

## License

This project is licensed under the MIT License. See the [LICENSE](LICENSE) file for details.
