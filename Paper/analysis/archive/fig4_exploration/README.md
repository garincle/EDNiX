# Figure 4 exploration (archived 2026-11-29)

Analyses tried for Figure 4 between Oct and Nov 2026 and dropped when the figure was
reduced to one message (profile shared by mammals, departures that follow the phylogeny,
reproducible across sites). Kept for traceability; **not imported by the paper code and
not maintained** (imports may point at their former locations).

| file | what it did | why dropped |
|---|---|---|
| `selection_validation.py` | former Fig. 4b-e: selection vs 10 random runs (noise pair classes, species gap S1, Mantel gradient, held-out convergence) | selection vs random does not change the phylogenetic signal on the 3D maps (P = .33); Mantel underpowered with 7 species |
| `fig4_selection_benefit.py`, `fig4b_selection_improvement.py`, `fig4_selection_heldout.py` | earlier versions of the same comparisons | superseded by the above |
| `fig4_species_structure.py` | S1-S3 species-structure statistics | used only by selection_validation |
| `fig4_power.py` | 7-species Mantel power | Mantel no longer a primary test |
| `fig4_maps_run.py` | Figure_4_maps runner (4a Mantel+K, harmonisation figure, Supp noise bins / profiles / surfaces) | figure folded into the paper Figure 4 (`paper_stats.figure4`) |
| `project_scripts/fig4_3d_control.py` | all / selected / random 3D-map control | result kept in the text (selected vs random P = .33) |
| `project_scripts/fig4_noise_dose.py`, `fig4_bins_plots.py` | K and identifiability by noise bin | no dose-response |
| `project_scripts/fig4_amplitude_phylo.py` | phylogeny of unnormalised amplitude | no phylogenetic signal in amplitude |
| `project_scripts/fig4_map_vs_profile.py` | voxel vs profile similarity, selected vs random | amplitude, not pattern, differs |
| `project_scripts/fig4_matrix_phylo.py` | same on correlation matrices | not needed for the message |
| `project_scripts/fig4_residual_phylo.py`, `fig4_rodent_pull.py`, `fig4_seed_stability.py`, `fig4_phylo_diag.py` | residual phylogeny, rodent leverage, seed stability diagnostics | diagnostics |

Also removed from the paper: Supp. Fig. 13b (raw species gap, selected vs random).
