# NextPyper's review notes

## Reviewer #1

Can be ignored. Clearly not familiar with the field.

## Reviewer #2

### Neo, Meso and Paleo polyploids

The reviewer does not like the free use of this terminology to describe the divergence of on the simulation. 
- This should be easy to clarify, either with a disclaimer, or simply by not using those terms.

**Takeaway:** Add disclaimer or change terminology to refer to the categories.

### Unrealistic homozygous samples in the population 

Reviwer considers that by simulating a single-allele per sample is too ideal and unrealistic to sequence recovery.
- We could add or rerun the simulation with 2 alleles that adds the heterozigosity the reviewer wants. 
- It comes into question if we should also accomodate the benchmark scoring accordingly: 
  - Should the scoring retrieve both alleles? Probably not, recovering any of the 2 is just fine. 
  - What about recovering both? That would show up as duplicated.
  - And if those recovered alleles are "chimeric"? Does the concept apply? 

**Takeaway:** Rerun the benchmark with the 2-alleles dataset.

### Diplodization modeling

Absolutely not, that goes beyond the scope of the benchmark. 


### Azorella tree (random pruning)

The reviewer did not like the random pruning we did on Azorella's gene trees (Ask Yann).

The wording is not very clear, but it seems like the reviewer believes that NextPyper by default runs in Ploidy mode
- Better to clarify that


### Capping

Yeah, the ploidy feature as it is currently constituted is not very effective, and arguably not recommended and even should be disencouraged.
- That's why the default is to NOT use it. 
- We do not claim the feature works, we are transparent and report the underwhelming results of the feature for the sake of completeness.
- The pairwise distance information (easier said than done), is a good idea to ramp up the feature... for a future version of NextPyper.

Regarding the Variant collapsing:
1. It is obvious from Figure 1 that it is after assembly. Hence it is always applied.
2. It compares across sequences in *collapse_alleles* by clustering, and against the probes in *homologs_filtering* and *split_loci_by_region*
3. "Given that tribbles accounted for at most 5% of loci across all samples and interseed settings (Table 1), this suggests that the vast majority of loci rely primarily on length and coverage filtering".
   1. I do not get the point on that one

### Variants considered alleles

It transpires that the "variants of the same length are considered alleles" in the variant capping step, was taken as if it was considered that way elsewhere.
- It is not. Maybe clarify that.

Older polyploids should not be at a greater risk of suffering from amplification bias since in most cases the probes are an outgroup of the clade of study.
- We do not filter whole sequences based on absolute length (we do it indirectly, based on probe coverage, i.e.relative length). We do have a minimum exon length, but that would exclude only one type of output. TODO: double-check this
- Coverage filtering is based on the probes, and hence exonic sequences, which should be well conserved and do not undergo the same indel and length variation as indels or flanking regions do. 


### 3. Simulation and empirical dataset mismatch

#### Conceptually 

Conceptually, we can bring a table from the original study to further contextualize Azorella.
  - But to think it falls outside the Simulation space ... Did you see figure 6?
  - The reviewer gives helpful sources for the context.

**Takeaway:** Add context to the Azorella dataset

#### Biologically

The reviewer does not like how the gene structure is modeled. Too far from target capture. Specifically, he would prefer that the sequences keep a piece of the introns, while keeping the gap, to not strip phylogenetic signal from the data. 
- Fair enough, but then it becomes trickier to score and evaluate.

There is a misconception. "Variants of identical length are NOT collapsed during SAUTE assembly". 

**Takeaway:** Include intronic flanking sequences in the second dataset.


### 4. Use of a more established empirical system

Fair enough. At the same time, finding a good system that is challenging (hard-to-resolve or unresolved), *and* resolved ...


### 5. Gemini evaluation

God kill me

#### 1. Functional and validation bugs

- **False-Positive Regex Validation:** This is not an issue, because when `split_matching_probes` runs in `mode="multi_probes"`, it handles unnamed capture groups just fine. Gemini is probably confused here with other uses of the same module (e.g.  rule `distribute_seeds`), where `mode=scfs` is used and does expect a named "probe" capture group. 
- **Unhandled single-sample:** We did not account for or cover NextPyper use with single-sample datasets because we thought this wasn't a scenario a user doing phylogenetic/evolutionary studies would encounter, since these necessarily entail multiple samples. NextPyper should work with samples >2. 
- **Unsafe directory iteration:** Good catch. Will be corrected.
- **gawk dependency:** We were unaware that the `match` awk function was gawk-specific. We will address that.
- **Silent Overwriting of Ploidy Settings Without --use-ploidy:** This is the mechanism to enforce the documented behavior: when `--use-ploidy` is not set, ploidy is ignored. Fair enough, an additional warning at the start of the Pipeline would not hurt. 

#### 2. Assembly, seed-clusteringg and Tribble architecture issues

- A Saute segfault is clearly a Saute bug, and that would lead to NextPyper crashing too. It is unclear to us from Gemini descrition in points 1. to 3., what are the conditions that are leading to such crash. It seems to be that Gemini believes that given certain input conditions, a combinatorics explosion could lead to the segfault. In our experience, they have only led to excessively long runtimes. Undesirable, but not critical. 
  - It does not help understanding that Gemini cites irrelevant factors on its explanation. For instance, `--max_variants 10` does not interact/affect `--selected_variants`, nor SAUTE's processing.
  - It would be more helpful to try to build a dataset that leads reproducibly to the putative crash so we can inspect it and address it. We would be happy to work on it, if reported in a Github Issue.
- Regarding point 4.: "`--interseeds sister` amplifies this collision in multi-sample runs... , which also risks cross-sample allele leakage in polyploid/hybrid datasets.
  - That "collision" is the whole point of the feature, not a bug. And it is precisely designed with polyploid/hybrid datasets in mind. "Collision" is probably not the best term to describe it.
  - I am unsure what Gemini exactly means by "cross-sample allele leakage". We believe it means that, for a given sample, getting alleles/variants sequences from another sample as part of the output, putatively induced by the sister-sample's seeds. The whole point of SAUTE's assembly algorithm is to ensure that the sequences that are part of the output are supported by the sample's own reads. Thus, if the samples output includes those sequences as part of the output, it is presumably because the samples do share those alleles/variants (_i.e._ biological rather than technical). It can come into question whether this is ALWAYS the case. In our experience developing NextPyper and using SAUTE, it does a great job and we have no reason to worry about technical artifacts there. However, one can argue that a to truly state it a deep SAUTE benchmark testing this issue in a broad set of conditions would be needed. 
- `config.yaml` gives control over many of the parameters of the pipeline:
  - We have as a pending task to properly describe them and detail their usage in the documentation. 
  - The seed lengths can actually be controlled (indirectly relative to the correcponding probe's length), both before and during SAUTE assembly through:
    - Before: `homolog_filtering/seeds/scf_min_cov`, controls the length/coverage filter precisely after seed assembly and before clustering.
    - During: `saute/assembly/target_cov` controls and filters out sequences that are not long enough (as a proportion of the seed's length). 
  - The identity for seeds clustering using vsearch is indeed hard-coded at 95%. It could be considered to expose it to the user.

#### 3. Platform and portability issues (MacOSX)

- Loosening version dependencies: Very helpful, thank you.
- Subenvironmnet Architecture mismatch: Is there something we can do about that?
- Rosetta emulation issues: This seems to be more of a Rosseta's problem. Can we help somehow?




***

Buenos días:

Me encuentro en proceso de legalización del documento adjunto (trámite número 1377529). Se trata de un certificado de calificaciones de mi maestría, expedido por la Universidad EAFIT.

En este momento, se me hace la siguiente observación:

"El documento se encuentra elaborado en otro idioma; el trámite de legalización se realiza sobre documentos expedidos por Instituciones de Educación Superior (IES) colombianas..."

Lo primero no quita lo segundo. El documento fue expedido por la Universidad EAFIT en inglés. No está claro por qué el hecho de que el documento haya sido expedido en inglés interfiere con la legalización. Cabe mencionar que un documento equivalente en español, expedido por la misma Universidad, ya fue legalizado en el trámite 1370879. 

A la luz de lo anterior, ¿podría proceder la legalización del documento en cuestión?

PQRS en MinEDU
Radicado: 2026-ER-0554069
Fecha de redicación: 2026-12-05 12:38:08 am