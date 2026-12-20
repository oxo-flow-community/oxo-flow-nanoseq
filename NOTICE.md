oxo-flow-nanoseq
Copyright (c) 2026 oxo-flow-community

This pipeline is a port of nf-core/nanoseq
(https://github.com/nf-core/nanoseq), version 3.1.0, authored by
Chelsea Sawyer, Yuk Kei Wan.

Licensed under the Apache License, Version 2.0 (the "License");
you may not use this file except in compliance with the License.
You may obtain a copy of the License at

    http://www.apache.org/licenses/LICENSE-2.0

Unless required by applicable law or agreed to in writing, software
distributed under the License is distributed on an "AS IS" BASIS,
WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
See the License for the specific language governing permissions and
limitations under the License.

---------------------------------------------------------------------
Upstream license

This port is derived from nf-core/nanoseq under the MIT license. The
upstream LICENSE must be included **verbatim** in this repository: fetch
it from the upstream repository at the ported commit
6e563e54362cddb8e48d15c156251708c22d0e8d and place it at LICENSE.upstream.
(Apache-2.0 §4(d): attribution notices from the Source form must be
retained.)

Additional upstream files copied or adapted into this repository
(check_samplesheet.py, bin/gtf2bed, assets/multiqc_config.yml, the
dumpsoftwareversions.py template, and the scripts/ helpers
create_yml.py, run_bambu.r, run_deseq2.r, run_dexseq.r — the last three
under the name run_<tool> in upstream bin/) are MIT-licensed by their
respective authors as part of nf-core/nanoseq. The condition-metadata
mapping fixes in create_yml.py and run_deseq2.r/run_dexseq.r (plus the
new sample_conditions helpers) are oxo-flow-community adaptations of
those MIT-licensed helpers.
---------------------------------------------------------------------
