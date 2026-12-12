# Software and acknowledgements

This study uses Ansys Fluent 2025 R2 for finite-volume simulation and native graphics. The solver and its licence are supplied separately by Ansys. NumPy, SciPy, Triangle, h5py, pandas, Gmsh, VTK, PyVista, Matplotlib, cmcrameri, Pillow and PyMuPDF support geometry, independent numerical checks and publication figures. The exploded-view illustration was rendered from the module geometry with Blender. The web application uses native browser APIs.

The colour scales use [Scientific colour maps](https://www.fabiocrameri.ch/colourmaps/) by Fabio Crameri, provided through [cmcrameri](https://github.com/callumrollo/cmcrameri). The viewer selects portions of these colour scales for contrast on dark backgrounds and displays the corresponding numerical intervals.

OpenAI Codex assisted with model construction, solver automation, numerical analysis, visualisation, documentation and manuscript drafting. Fluent supplies the three-dimensional conjugate solutions. The web application solves two additional conduction problems in the browser, one for the original cells with prescribed contact temperatures and one for a width-averaged model of sheet placement. The exploded illustration identifies parts and carries no numerical scale.

## Workflow references

The presentation follows the author's [earlier computational study](https://github.com/yazyeah/x57-dep-cfd). The following resources informed figure preparation, academic writing or code review.

- [Figures for Papers](https://github.com/ChenLiu-1996/figures4papers), [Nature Skills](https://github.com/Yuan1z0825/nature-skills), [Academic Figure Skill](https://github.com/liuhao030922/academic-figure-skill), [Scientific Paper Plot Skill](https://github.com/FFFxueGawaine/sci-paper-plot-skill) and [Science Plot Formatter](https://github.com/preordinary/science-plot-formatter).
- [Research Paper Writing Skills](https://github.com/Master-cai/Research-Paper-Writing-Skills) and [Academic Writing Skills](https://github.com/oceangis/skill_academic-writing-skills).
- T. Kassis, V. Agarwal, Y. He, D. Patel and A. M. Brueckner (2026). [Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents](https://arxiv.org/abs/2609.00065). [Project repository](https://github.com/K-Dense-AI/scientific-agent-skills).
- [Karpathy coding guidelines](https://github.com/multica-ai/andrej-karpathy-skills).
