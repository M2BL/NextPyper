Systematic Biology

For peer review only. Do not cite.

Complete List of Authors: Villanueva Corrales, Simon ; Institute of Botany Czech Academy of

Stay on Target! NextPyper: a Pipeline for Assembling Target
Capture Data in Polyploids

Manuscript Type: Research Article

Date Submitted by the
Author:

Sciences, Molecular Biology and Bioinformatics
Bertrand, Yann; Czech Academy of Sciences, Institute of Botany
Schmickl, Roswitha; Charles University, Department of Botany, Faculty of
Science; Institute of Botany Czech Academy of Sciences, Molecular
Biology and Bioinformatics

NextPyper, polyploids, target capture, genome tree, tribble, SAUTE,
phylogenomics

Manuscript ID USYB-2026-200

03-Aug-2026

Journal: Systematic Biology

For Peer Review Only

Keywords:

http://mc.manuscriptcentral.com/systbiol

Page 1 of 79

Systematic Biology

DRYAD information

Have you or will you be depositing
data needed to support reported
analyses in DRYAD (datadryad.org)?

 Yes

If yes, please provide the Dryad-supplied Reviewer URL and DOI
*Please note that you must also include these upon first mention in your paper and in
a Data Availability Statement (see our Data Policy in the Instruction for Authors)

Reviewer URL

http://datadryad.org/share/LINK_NOT_FO
R_PUBLICATION/TihKXJMjpBhUWcP2a
dGkPsd3z1iGQBsQNZX7r5oWaRU

Dryad DOI

https://doi.org/10.5061/dryad.5tb2rbpm2

If this is a new submission and you have data (script/code) but have not yet
submitted it to Dryad (Zenodo), you may do so now and include the links here prior to
completing submission. Alternatively, you will be given a link in your submission
confirmation letter that will direct you to Dryad to complete this step. In this case, you
must supply to the links to the editorial office to update the ScholarOne record before
it can be sent out for review. If this is a revision, you should already have the
necessary links from your initial submission.

For Peer Review Only

http://mc.manuscriptcentral.com/systbiol

1

2

3

4

5

6

7

8

9

10

11

12

13

14

15

16

17

21

22

23

24

25

26

27

28

29

30

31

32

33

34

35

Systematic Biology

Page 2 of 79

Stay on Target! NextPyper: a Pipeline for Assembling Target Capture Data in Polyploids

SIMON VILLANUEVA CORRALES1, ROSWITHA E. SCHMICKL1,2 AND YANN J.K. BERTRAND1*

1Institute of Botany of the Czech Academy of Sciences, Průhonice, Czech Republic;

2Department of Botany, Faculty of Science, Charles University, Prague, Czech Republic;

*Correspondence to be sent to: Yann.Bertrand@ibot.cas.cz

Abstract.–Target  capture  technologies  have  fostered  an  unprecedented  proliferation  of  high-

18 multiple samples in order to guide the de novo assembly. Through simulations, we have established

throughput sequencing projects and a concomitant development of novel algorithms for the assembly

of  short  reads.  This  expanding  methodological  arsenal  has  brought  remarkable  insights  into

evolutionary  relationships  across  numerous  taxonomic  levels,  especially  in  groups  with  limited

genomic resources. However, large scale phylogenomic studies often exclude allopolyploids due to

the challenges in resolving individual gene copies derived from the presence of multiple subgenomes

within the same individual. This omission induces a blindspot in our understanding of allopolyploids

evolutionary  dynamics,  including  their  parentage,  number  of  origins  and  their  role  in  species

diversification. Here we introduce NextPyper, a methodological innovation that recovers homoeologs

from  target  capture  data  in  higher-level  polyploids.  It  leverages  the  information  gathered  from

For Peer Review Only

where NextPyper outperforms other tools. Furthermore, we have demonstrated its utility on empirical

data by analyzing a published multilocus dataset of the plant genus Azorella consisting of individuals

with ploidal levels ranging from 2x to 10x. We explored how parameter choice affected sequence

recovery and integrated our pipeline into a phylogenetic workflow that reconstructed the sampled

Running heads. ASSEMBLY OF TARGET CAPTURE DATA IN POLYPLOIDS

Keywords: NextPyper, polyploids, target capture, genome tree, tribble, SAUTE

species reticulated history.

19

how parameters such as homoeolog divergence, tree depth and read coverage affect loci separation.

20 We have benchmarked our approach against alternative pipelines and exposed the parameter range

The transformative role of target capture on phylogenomics cannot be overstated, as it has

spawned a whole ecosystem of wet lab protocols and associated bioinformatics workflows, bringing

unprecedented insights into the tree of Life. Also known as target enrichment, sequence capture, and

anchored  hybrid  enrichment,  the  method  covers  a  family  of  technologies  designed  to  sequence  a

common set of homologous loci in different samples. Target capture and its variations (e.g., Hyb-

Seq, which combines target sequence capture with genome skimming) typically use RNA probes to

enrich sequencing libraries for specifically targeted loci (Faircloth et al. 2012; Lemmon and Lemmon

http://mc.manuscriptcentral.com/systbiol

1

Page 3 of 79

Systematic Biology

36

37

38

39

40

41

42

43

44

45

46

47

48

49

50

51

52

53

54

55

56

57

58

59

60

61

62

63

64

65

66

67

2013;  Weitemier  et  al.  2014).  Although  target  capture  is  commonly  applied  to  obtain  organellar

genomes, the focus hereafter is on selected nuclear loci, when hundreds to thousands of low or single-

copy nuclear targets such as genes, exons, or ultra-conserved elements are identified from genomes,

transcriptomes, or genome skimming data in order to capture homologous genomic regions with high

specificity. From the selected sequences, referred to as probes, short 80-120 bp biotinylated RNA

oligonucleotides are designed, to create a bait kit used to process samples from the same or different

species.  After  breaking  genomic  DNA  into  short  fragments,  baits  are  hybridised  to  the  DNA

fragments matching the target loci, which are then captured and often PCR-amplified, while much of

preprocessing (e.g., trimming, adapter removal), locus recovery (e.g., mapping or de novo assembly)

and postprocessing (e.g., paralog filtering, allele phasing, alignment generating). Applied to many

branches of the tree of Life, target capture occupies a prominent place in modern phylogenomics,

the unbound fraction is discarded (Gnirke et al. 2009; Cronn et al. 2012; Weitemier et al. 2014). The

enriched  library  is  then  sequenced  on  a  short-read  high-throughput  platform.  A  plethora  of

bioinformatics  pipelines  has  been  developed  (see  Joyce  et  al.  2025  for  a  review)  for  read

especially for non-model organisms. Groups as diverse as Vertebrata (e.g. Pleuronectoidei flatfish in

Atta  et  al.  2022),  Arthropoda  (e.g.  Lepidoptera  in  Breinholt  et  al.  2018)  and  Mollusca  (e.g.

Neogastropoda in Fedosov et al. 2024) have all benefited from the ensuing data explosion. Arguably,

the  plant  community  has  been  a  major  actor  in  the  development  and  adoption  of  the  technology.

Target capture has revolutionised plant phylogenomics by unlocking the vault of genetic data from

herbarium specimens (Brewer et al. 2019), removing thus a major sampling bottleneck. Moreover, it

has been instrumental for reconstructing species trees in the face of rapid radiations, lineage sorting,

and introgression, (Nicholls et al. 2015; Kadlec et al. 2017; Mitchell et al. 2017; Larridon et al. 2020;

For Peer Review Only

Thomas et al. 2021). Because of its ability to retrieve the variable regions flanking targeted exons,

fine grain resolution in closely related taxa can be produced, down to the population (Farhat et al.

2023) or even to the clone level (Woudstra et al. 2025). The rapid uptake of the technology has been

facilitated by off-the-shelf bait kits, called ‘general’ or ‘universal nuclear’ probe sets, developed for

capture across wide evolutionary breadth (McLay et al. 2021).

Among other achievements, universal sets have allowed researchers to infer the backbone of

the  Angiosperms  tree  (Zuntini  et  al.  2024)  with  the  Angiosperms353  kit  -A353-  (353  markers)

(Johnson et al. 2019), resolve the main relationships across bryophytes (Bechteler et al. 2023) with

the  GoFlag  451  kit  (451  markers)  for  flagellate  land  plants  (Breinholt  et  al.  2021)  and  explore

phylogenies from family to subphylum level in filamentous Ascomycetes with the UnFATE kit (195

68 markers)  (Ametrano  et  al.  2025).  Combined  with  custom  baits,  tailored  for  specific  groups  and

69

70

designed  for  finer-scale  investigation,  universal  sets  enable  the  integration  of  data  from  separate

studies.

http://mc.manuscriptcentral.com/systbiol

2

Systematic Biology

Page 4 of 79

71

72

73

74

Diploid taxa are overwhelmingly present in phylogenomics studies, whereas polyploids are

conspicuously  overlooked,  thereby  creating  a  blindspot  in  our  comprehension  of  the  tree  of  Life.

Polyploidy, resulting from one or more whole‐genome duplication (WGD) events, refers to organisms

that have more than two paired sets of chromosomes (Soltis and Soltis 2016). Polyploidy has shaped

75 many lineages (Otto and Whitton 2000; Otto 2007), and is a pervasive evolutionary force in plants.

become subgenomes in an allopolyploid, each with its distinct evolutionary history.

The consequences of polyploidy are the subject of intense research, especially in its relation

with  speciation,  adaptation,  and  other  broad  evolutionary  and  ecological  implications.  Polyploidy

86 might reshape the genomic architecture, leading to biased retention and sub‐ or neofunctionalization

87

of  the  duplicate  genetic  material,  changing  transcriptomic  regulation,  and  triggering  epigenomic

88 modification (Conant et al. 2014). In the long run, diploidization induces the loss of duplicated genes

It  has  been  estimated  that  nearly  one-third  of  contemporary  vascular  plants  are  recent  polyploids

(Wood et al. 2009; Barker et al. 2016), while ancient polyploidization events occurred in virtually all

ancestral plant lineages (Leebens-Mack et al. 2019a). Polyploids originate from either a hybridisation

or  somatic  chromosome  doubling  event.  The  resulting  individual  contains  two  or  more  sets  of

genomes from divergent taxa (allopolyploids), or from the same species (autopolyploids). However,

the auto- and allopolyploid categories bracket a polyploid‐formation spectrum, with many biological

cases  falling  in  the  perilous  middle  ground  (Li  et  al.  2021).  The  associated  progenitor  genomes

For Peer Review Only

Following  the  terminology  introduced  in  Glover  et  al.  (2016),  ‘homoeologs’  refer  to

duplicated genes or chromosomes that originated by speciation and were brought back together in the

same  genome  by  allopolyploidization  and  ‘ohnologs’  to  those  that  originated  by  whole-genome

duplication  in  autopolyploids.  Arguably,  subgenome  labelling  in  complex  polyploids  requires

inferring  the  pattern  of  genomic  inheritance:  Consider  a  hexaploid  that  originated  from  an

allopolyploidy  event  between  a  diploid  and  an  autotetraploid.  Homologous  subgenomes  in  the

autotetraploid  are  ohnologs,  whereas  each  of  them  displays  a  homoeologous  relationship  with  a

subgenome  from  the  diploid  parent.  For  the  sake  of  completeness,  ‘paralog’  applies  hereafter  to

duplicated  genes  that  have  not  originated  from  a  whole  genome  duplication,  e.g.  ectopic

recombination and aneuploidy.

76

77

78

79

80

81

82

83

84

85

89

90

91

92

93

94

95

96

97

98

99

and returns much of the genome back to the singleton state.

100

Early  generation  polyploids  are  termed  neopolyploids  and  usually  exhibit  considerable

101 meiotic  complexity,  including  multivalent  pairing,  multisomic  inheritance,  and  the  production  of

102

103

104

unbalanced gametes (Ramsey and Schemske 2002). At the other extreme, in paleopolyploids most of

the duplicated genome is silenced or underwent diploidization as observed in flowering plants, all

descending from the same polyploid event (Leebens-Mack et al. 2019b). Mesopolyploids occupy the

http://mc.manuscriptcentral.com/systbiol

3

Page 5 of 79

Systematic Biology

105

106

107

108

109

110

111

112

113

114

115

116

117

118

119

120

121

122

123

124

125

126

127

128

129

130

131

132

133

134

135

136

137

138

139

during sequence assembly, on the other it could obscure the identity of the progenitors.

Tracing  the  cycles  of  polyploidization  and  diploidization  through  time  and  inferring

intermediate position: Having stabilised their genome by restoring bivalent chromosome pairing, they

often contain largely intact subgenomes (Li et al. 2021).

Following polyploidization, the newly assembled genomes are shaped by processes that foster

genetic diversity and those that erode it. Specifically, they might display lower genetic variation as

the  result  of  the  population  bottleneck  associated  with  the  onset  of  polyploidization.  Conversely,

polyploidy might preserve genetic variability, when they arise repetitively from the same progenitors

and hence maintain in their genomes the variation present in the progenitors’ population (Rothfels

2021).  Moreover,  extensive  hybridisation  with  non-parental  diploid  or  polyploid  lineages  might

follow  in  the  aftermath  of  the  polyploidization  event,  leading  to  vastly  introgressed  polyploid

genomic  content  (Stebbins  1971;  Schmickl  and  Yant  2021;  Leal  et  al.  2024)  and  thus  increased

genetic variability. Finally, additional gene copies increase targets for mutation and thus allow the

accumulation  of  recessive  alleles  in  heterozygous  states  (Hojsgaard  and  Hörandl  2015).

Consequently, polyploid genomes might follow complex trajectories that interfere with our attempts

at  clarifying  their  origins:  On  the  one  hand,  higher  variability  might  help  distinguish  homoeologs

For Peer Review Only

post‐polyploidization processes requires disentangling a complex web of phylogenetic reticulations,

which ought to be apprehended with massive amounts of sequencing data. Given its ability to obtain

a wealth of homologous loci in non-model organisms in a cost-effective manner, target capture has

gained traction as a promising approach for investigating the evolutionary history of polyploids. Once

sequence data for low/single‐copy nuclear loci are acquired, there remains the problem of accurately

retrieving  and  distinguishing  copies  of  each  homoeolog  in  allopolyploids  and  ohnolog  in

autopolyploids  (Oxelman  et  al.  2017).  Only  when  the  different  copies  are  disentangled,  can  the

sequence data be analysed in order to infer phylogenies that are represented as networks, instead of

strictly bifurcating trees. Yet, the “multiple gene copy problem” (Griffin et al. 2011) is a major hurdle

in  polyploid  phylogenetics  and  challenges  the  recovery  of  distinct  copies  from  the  subgenomes,

especially when short-read next-generation sequencers are used to generate data. However, there have

been significant recent developments in this area. We might identify three families of approaches that

tackle polyploid sequence recovery from target capture data: (i) methods that dissolve the problem

by bypassing it, (ii) those that solve it by sorting the reads according to their genome of origin by

comparing to a reference assembly, and (iii) strategies that attempt to resolve the issue during the

assembly step.

(i) The first family tries to circumvent the problem by relying on the output of commonly used

locus extraction methods initially designed for handling diploid taxa (e.g., HybPiper Johnson et al.

2016).  When  assembling  reads  from  an  allopolyploid,  an  assembly  pipeline  would  be  applied  to

http://mc.manuscriptcentral.com/systbiol

4

140

141

142

143

144

145

146

147

148

149

150

151

152

153

154

155

156

157

158

159

160

161

162

163

164

165

166

167

168

169

170

171

172

173

174

Systematic Biology

Page 6 of 79

retrieve  a  single  sequence  per  locus  that  might  represent  a  homoeolog,  a  paralog  or  a  chimeric

sequence  (Šlenker  et  al.  2021).  The  central  assumption  here,  is  that  genuine  homoeologs  will  be

randomly sampled from each of the subgenomes at different loci. The sequence dataset is then used

to build a gene tree for each locus. From these trees, a hybrid network is estimated using a method

that takes into account incomplete lineage sorting (ILS) and gene flow, such as the SNaQ algorithm

in PhyloNetworks (Solís-Lemus et al. 2017). This approach has been followed by Ning et al. (2026)

in the context of tetra-, hexa- and decaploids. Designed to infer a hybrid network, the SNaQ pseudo-

likelihood method calculates the inheritance probabilities of genetic components from two parental

further.

In  (ii),  we  place  methods  that  solve  the  homoeolog  recovery  problem  by  relying  on

20 tips (e.g., Yang et al. 2025). Because of its flaws, this family of approaches will not be considered

lineages  to  the  hybrid,  and  then  computes  the  optimal  network  based  on  these  estimates.  Despite

obvious  resemblances,  a  hybrid  network  is  a  rough  approximation  of  a  polyploid  network  and,

conceptually,  a  very  different  object.  Reticulation  nodes  in  a  polyploid  network  represent  the

combination of two complete evolutionary histories, whereas in a hybrid network they are associated

with  a  particular  fraction  of  the  genome  that  introgresses,  a  fraction  that  needs  to  be  estimated

(Rothfels 2021). It is unclear how a hybrid network would apprehend polyploid complexes, where

lower  ploidy  polyploids  serve  as  progenitors  to  higher  ploidy  taxa.  Moreover,  polyploid  network

algorithms do not scale well with increasing the number of samples and are typically run with about

For Peer Review Only

preliminary assemblies either to sort the reads according to their subgenome-of-origin or to provide

a  reference  for  read  phasing.  The  read  sorting  approach  had  been  implemented  in  HybPhaser

(Nauheimer et al. 2021), built as an extension of HybPiper. It detects putative hybrids by assessing

the amount of heterozygous sites in HybPiper assemblies. Reads from suspected hybrids are sorted

by mapping on the non-hybrid reference assemblies. Finally, the sorted reads are assembled de novo

with HybPiper. The pipeline has been applied to infer the origin of lower ploidy allopolyploids: (4x:

e.g., Nauheimer et al. 2021; Bloesch et al. 2022; Bradican et al. 2023). The potential shortcomings of

this workflow have been anticipated in its initial description: It requires to include references that are

sufficiently  similar  to  the  actual  parental  lineage  to  achieve  effective  mapping.  Consequently,  its

performances deteriorate in meso- and paleopolyploids. Moreover, for the reference sequences, high

assembly  quality  in  terms  of  sequence  length  and  locus  coverage  is  key  to  obtain  complete

homoeologous loci. Although not a strict requirement, knowledge of the ploidal levels of the putative

hybrids would guide the analysis.

In read phasing strategies, reads are mapped to reference sequences (typically a reduced set

of scaffolds obtained from the very same reads with a de novo assembler) for each sample, and variant

sites  are  detected.  If  variants  are  connected  by  read  data,  they  can  be  phased  into  short-range

http://mc.manuscriptcentral.com/systbiol

5

Page 7 of 79

Systematic Biology

175

176

haplotypes, which correspond in polyploids to allelic variants of ohnologs and homoeologs. The first

workflow  to  adopt  this  strategy  (Kamneva  et  al.  2017)  used  a  genome  assembly  as  reference  for

177 mapping,  called  variants  with  GATK  HaplotypeCaller  (McKenna  et  al.  2010)  and  reconstructed

192 We ought to point out that to the best of our knowledge this approach has never been explored in the

178

179

180

181

182

183

184

185

186

187

188

189

190

191

193

194

195

196

197

198

199

200

201

202

203

204

205

206

207

208

209

al. 2023; Sigel et al. 2025).

In the last family (iii), ohno/homoeolog recovery is performed during de novo read assembly.

SORTER2 has been applied to datasets containing a single or few allotetraploids (Mendez-Reneau et

haplotypes  with  HapCompass  (Aguiar  and  Istrail  2012).  Kates  et  al.  (2018)  described  a  modified

pipeline which maps reads on HybPiper supercontigs and uses WhatsHap (Patterson et al. 2015) for

reconstructing the haplotypes. This approach for homoeolog recovery was applied to three species of

allotriploid  mosses  (Patel  et  al.  2023).  Due  to  their  reliance  on  tools  designed  for  diploids,  these

pipelines  could  be  limited  in  their  ability  to  phase  polyploids.  As  an  improved  version  of  this

workflow, the PATÉ pipeline (Tiley et al. 2024) includes the ploidy of the samples to inform variant

calling and apply haplotyping algorithms tailored for polyploids. As an alternative, the SORTER2

pipeline  (Mendez-Reneau  et  al.  2023)  relies  on  the  ability  of  short-read  assemblers  to  separate

divergent homoeologs during the assembly. Instead of using the filtered scaffolds from HybPiper as

reference, it maps directly on the unfiltered sequence output of SPAdes (Bankevich et al. 2012) and

phases  the  low-divergence  homoeologs  with  a  phasing  algorithm  that  assumes  diploid  data.

For Peer Review Only

literature, arguably because of a major hurdle. Indeed, De Bruijn graph (DBG) short-read assemblers

notoriously struggle to assemble reads from very similar loci. A DBG consists of nodes (k-mers that

appear frequently in reads) and edges connecting these nodes that are labelled by substrings from

reads (Compeau et al. 2011). Homoeologous genes usually exhibit variability in a few sites separated

by stretches of homozygosity, but they also contain highly divergent regions. The conserved regions

could be functionally constrained exons, variable sites allelic variants, while the divergent parts would

correspond  to  introns  and  flanking  regions.  In  the  compressed  graph,  reads  from  the  conserved

regions might end up co-assembled in the same node. Such nodes would be connected by “bubbles”

representing heterozygous variants, where a path diverges and then re-converges in the graph, and

“superbubble” consisting of bubbles nested within bubbles (Dabbaghie et al. 2022). Homoeologous

introns  would  usually  be  separated  into  different  nodes  that  would  fork  at  the  homozygous  node.

Once the graph is constructed, it is traversed, tracing the sequence from one node to the next, in order

to  connect  the  sequences  and  produce  the  contigs.  In  linear  areas  of  the  graph,  the  path  is

unambiguous.  The  problem  ensues  with  forks  and  bubbles  which  cause  nodes  to  have  multiple

incoming and outgoing edges. Assemblers deploy a battery of heuristics to mitigate these issues, e.g.,

by filtering k-mers that appear at low-frequency, removing dead-end paths, and selecting preferential

paths  according  to  k-mer  coverage.  However,  these  techniques  might  not  be  appropriate  for

http://mc.manuscriptcentral.com/systbiol

6

Systematic Biology

Page 8 of 79

homoeolog recovery, especially at low read coverage, as they tend to collapse locus variability of

similar  genes  into  a  single  consensus  contig.  Conversely,  in  divergent  homoeologs,  variant-rich

regions might end up in different contigs, whereas a homozygous region might be assigned to a single

contig. Nevertheless, we shall demonstrate that assemblers that employ reference sequences to assist

during de novo assembly such as SAUTE (Sequence Assembly Using Target Enrichment) (Souvorov

and Agarwala 2021) are adequate for homoeolog (and ohnolog to some extent) recovery. We have

designed a new pipeline called NextPyper, that relies on the SAUTE de novo assembler for retrieving

all  homoeologs  obtained  from  target  capture  data  derived  from  polyploids  with  complex,  nested

polyploidy histories. The present contribution is devoted to describing our pipeline, benchmarking it

against  alternative  workflows  for  homoeolog  discovery  on  simulated  data  and  applying  it  to  an

empirical dataset. NextPyper is freely available at https://github.com/M2BL/NextPyper.

For Peer Review Only

210

211

212

213

214

215

216

217

218

219

220

221

http://mc.manuscriptcentral.com/systbiol

7

Page 9 of 79

Systematic Biology

231 mentioned  in  the  current  article  are  provided  in  Table  S1  for  the  tools  included  in  the  NextPyper

222

223

224

225

226

227

228

229

230

232

233

234

235

236

237

238

239

240

241

242

243

244

245

246

247

248

249

FIGURE 1. Flowchart depicting NextPyper’s workflow. The three main elements of the pipeline are

highlighted with large coloured blocks. Operations are executed at the level of a sample, a collection

of loci or probes as indicated by coloured arrows; their products are indicated in yellow. Individual

steps are described in the main text.

Alt text: Flowchart depicting NextPyper’s workflow.

METHODS

NextPyper workflow

Detailed  information  about  the  bioinformatics  tools  (version,  reference  and  web  link)

pipeline and Table S2 for those used for benchmarking and analysis of empirical data.

As a workflow management system, we used SnakeMake (Köster and Rahmann 2012) in order to

orchestrate  chained  and  parallel  execution  of  command  line  applications  and  integrate  inputs  and

outputs between dependencies. The workflow consists of four main stages (see Fig. 1): (i) reads and

probes processing, involving read trimming, plastid contaminants filtering and probes translation, (ii)

initial scaffold assembly and preparation of the set of sequences for guiding the assembly, (iii) guided

assembly  of  putative  homoeologs,  and  (iv)  identification  of  the  exon-intron  structure  within  each

scaffold followed by computation of per locus alignments. Before detailing those stages, we shall

describe key elements of the pipeline: how the SAUTE assembler works and how we obtain guiding

For Peer Review Only

The SAUTE de novo assembler

for improving the assembly of repetitive regions, its defining feature is the ability to assist short-reads

assembly with user-provided sequences, hereafter referred to as SAUTE Assembly Targets (SATs).

The tool finds homologs of SATs supported by reads during the assembly phase, which guides the

search and limits the complexity of the assembly graph exploration. SAUTE starts by building two

At the heart of the NextPyper pipeline lies the SAUTE de novo assembler: Initially designed

sequences for the assembler.

De Bruijn graphs (DBG) based on different k-mer sizes. The longest k-mer is dubbed the primary k-

250 mer and produces the primary DBG, likewise the shortest is designated as the secondary k-mer and

251

252

253

254

255

256

generates the secondary DBG. The former is the default graph for guiding the assembly, while the

latter is instrumental for resolving graph regions with low-coverage. For each SAT, the algorithm

finds subgraphs in the primary DBGs that harbour edges displaying k-mers with a sufficiently high

similarity score to the k-mers from SATs called ‘seeds’. Seeds on the primary DBG serve as starting

points for assembly. Paths are extended bidirectionally from seeds. When a path cannot be extended

using the primary DBG because of low read coverage, the secondary DBG is checked for extension

http://mc.manuscriptcentral.com/systbiol

8

257

258

259

260

261

262

263

264

265

266

267

268

269

270

271

272

273

274

275

276

277

278

279

280

281

283

284

285

286

Systematic Biology

Page 10 of 79

at  this  location,  while  reverting  to  the  primary  k-mer  for  the  next  step  of  the  assembly.  After  all

extensions from primary and secondary DBGs are completed, SAUTE produces a variation graph

(assembly graph) whose variants are further filtered using read and pairing information. NextPyper

sets the default for the coverage threshold at 20% of SAT sequences, which means that a path is only

preserved  if  its  length  exceeds  a  fifth  of  the  SAT’s  length  used  to  assemble  it.  Finally,  paths  are

extended  beyond  the  ends  of  what  can  be  assembled  using  SATs,  which  in  the  context  of  target

capture data allows to recover the ‘splash regions’ flanking the targeted exons. NextPyper implements

an elaborated procedure for obtaining and refining the SATs, which is explained below. Here, the

when hybridisation was performed with the A353 bait kit).

critical point is that each SAT is associated with a probe sequence used as input for NextPyper. Probes

Selecting  appropriate  primary  and  secondary  k-mers  is  key  for  resolving  complex  graphs

homoeologs) create bubbles in the De Bruijn graph. Bubbles might range in size from isolated SNPs

could be the sequences used as template for the baits or a set of sequences that are similar to the

captured loci (e.g. ‘Mega353’ targets -McLay et al. 2021- that extends the probe set bioinformatically

where  reads  originating  from  similar  sequences  (e.g.  allele  polymorphisms,  paralogs,  ohnologs  or

For Peer Review Only

to long stretches that characterise distinct paralogs. By default, SAUTE infers the k-mer sizes from

the read length  only. However, we observed in our simulations that homoeolog separation is also

influenced by read coverage. Consequently, we have devised a strategy that selects the k-mer sizes

as a function of read coverage and length (see additional material and method for implementation

details). SAUTE parses the variation graph using its own heuristics to obtain the sequence variants

for the final assembly. For complex components, the large number of SNPs leads to combinatorial

explosion  during  path  exploration,  which  in  turn  generates  an  astronomical  number  of  variants.

SAUTE offers the option to select the best variants based on k-mer coverage. Despite its procedure

variants that persist even after they are clustered by sequence similarity (in the allele collapsing step).

for finding the best supported paths, some components are disentangled into a tremendous number of

structure, saturated with dead-ends and bubbles, that give a ‘furry’ aspect to the graph. Drawing from

a pop culture reference, we refer to these graph components as ‘tribbles’ (see Fig. 2 for comparing a

tribble vs a well resolved component).

http://mc.manuscriptcentral.com/systbiol

9

282 When such components are visualised in Bandage (Wick et al. 2015), they present a very distinctive

Page 11 of 79

Systematic Biology

287

288

289

290

291

292

293

294

295

296

297

298

299

300

301

302

303

304

305

306

307

308

309

310

311

312

313

well resolved assembly graph.

FIGURE 2. A Bandage representation of two components from two assembly graphs of an Azorella

decaploid individual matching the same probe. The component on the left-hand side was assembled

by  SAUTE  with  default  parameters.  It  co-assembled  a  multitude  of  on-  and  off-target  reads,

producing a swarm of bubbles and dead-ends characteristic of a tribble. The component on the right-

hand  side  was  re-assembled  from  the  same  data  with  more  stringent  parameters.  In  line  with  the

ploidal level, SAUTE resolved the component into five scaffolds.

Alt text: Graphical representation of two components matching the same probe. On the left hand side,

the component, assembled with default SAUTE parameters, illustrates the concept of tribble. The

right hand side component was obtained after re-assembly. The tribble has been transformed into a

For Peer Review Only

In the Azorella empirical dataset analysed below, some higher-level ploidy (more than two

subgenome donors) accessions were dominated by tribbles, occurring in half of the probes. A single

tribble could be resolved in as many as 1030 variants, many of which are chimeras that assembled

reads  from  separated  loci  (see  Fig.  S1).  From  a  biological  standpoint,  tribbles  are  caused  by  the

association into the same component of reads that originate from different alleles, different genes

from the same gene family or even from any genomic region with homologous domains. From an

assembly perspective, a  number of  factors  might  influence  the  formation of  tribbles,  chief  among

them is the choice of assembly parameters, especially the k-mer size. Unlike assemblers that employ

several k-mer values during the assembly graph construction (e.g. SPAdes uses values from the {21,

33, 55, 77, 99, 111, 127} set as long as it does not exceed 80% of the read length), SAUTE processes

all input reads with only two k-mer sizes. Such approach has clear limitations in highly heterogeneous

data, such as those originating from target capture data, which might display differential enrichment

between targeted genes, and contain a variable number of gene copies due to paralogy and polyploidy.

Our solution to the variant explosion problem is to gather the reads that generated tribbles in the initial

SAUTE assembly by mapping reads to the tribblesome sequences and to perform a re-assembly based

http://mc.manuscriptcentral.com/systbiol

10

314

315

316

317

318

319

320

321

322

324

325

326

327

328

329

330

331

332

333

334

335

337

338

339

340

341

342

343

344

345

346

Systematic Biology

Page 12 of 79

on different parameters. In more details, NextPyper first identifies problematic components that have

been resolved during the initial assembly in more than a user-defined maximum number of variants

(default 10). Variants of the same length in a given component are considered alleles, and hence are

counted  only  once.  Then  the  associated  loci  are  identified:  Because  NextPyper  maintains  the

connection  between  loci,  probes,  SATs  and  variants,  it  is  trivial  to  collect  all  variants  that  are

associated  with  a  given  locus.  Here,  we  highlight  that  the  collected  variants  might  originate  from

tribbles or from perfectly linear components. Importantly, they come from the targeted loci that have

captured  reads  that  are  difficult  to  properly  assemble.  We  select  a  subset  of  variants  from  each

323 mer count. This set is used as a template for mapping the reads from the initial assembly. Mapping is

component that include at least one sequence of each recovered length. Selection is based on the k-

is increased to 50% of the scaffold length (see below for details about threshold selection). After re-

performed with minimap2 (Li 2018), and properly paired reads are identified with SAMtools (Li et

al. 2009). The collected reads are subjected to SAUTE re-assembly using more stringent parameters:

K-mer size is decreased to 70% of the initial value for the primary graph and SAT coverage threshold

assembly,  tribbles  might  persist  in  the  variation  graph,  in  which  case  the  number  of  reported

sequences  is  capped  to  the  maximum  allowed  number  of  variants  with  the  highest  k-mer  counts.

Sequences originating from tribbles are flagged so as to raise caution about their potential chimeric

nature. Although SAUTE’s publication reported high sensitivity and precision when distant orthologs

were  used  to  guide  the  assembly  (identity  as  low  as  75%  with  the  sequenced  loci),  we  observed

improved  homoeolog  recovery  rates  when  using  highly  similar  targets  (data  not  shown)  when

working with allopolyploids. Despite being included in the SATs set when no better targets could be

obtained, probe sequences usually fail to match reads from homoeologs in SAUTE. Consequently,

For Peer Review Only

SATs assembly

SAT sequences.

In  order  to  generate  high  quality  nucleotide  sequences  (SATs)  for  guiding  the  SAUTE

assembly,  we  benchmarked  MetaSPAdes  (Nurk  et  al.  2017)  and  MEGAHIT  (Li  et  al.  2015)  on

simulated sequencing data. Metagenomics-focused de novo assemblers have been reported to produce

accurate assemblies at the low sequencing depths and uneven read coverage that characterise target

capture data (Allio et al. 2020). We tested these tools against ground truth sequences that ranged in

ploidy  from  tetraploidy  to  dodecaploidy  (see  simulated  data  below).  We  found  that  MetaSPAdes

outperformed MEGAHIT on all reported metrics: fraction of recovered genome, LGA50, length of

336 most of the NextPyper pipeline upstream from the assembler is dedicated to generate high quality

347 mis-assembled contigs, etc. (see Supplementary Tables S3-8 and additional materials and methods).

348

Consequently, we adopted MetaSPAdes for the first de novo assembly step in our pipeline.

http://mc.manuscriptcentral.com/systbiol

11

Page 13 of 79

Systematic Biology

349

350

After building the DBG, MetaSPAdes explores the graph in order to retrieve the paths that

will be converted into scaffolds with no other information than the signal contained in the k-mers.

351 We, on the other hand, have access to additional data, namely that the exons of the targeted genes

352 must be homologous to the probes. Consequently, we can improve the graph search by directing the

353

354

355

356

357

358

359

360

361

362

363

364

365

366

367

368

369

370

371

372

373

374

375

376

377

378

path selection through the nodes that match the probes. Because the final SPAdes scaffolds do not

always match the paths embedded in the assembly graph (due to J-lines resolution when parsing the

GFA), we implemented a path-to-sequence module that checks for (and removes) edge overlaps when

handling  J-lines  to  regenerate  the  scaffolds  from  the  GFA.  We  then  parse  the  assembly  graph  (a

compressed DBG) with path information as a bidirected graph modelling the double-stranded nature

of DNA. Sequences are stored in the node labels. Each node can be traversed in two directions: either

left  to  right  (+  orientation)  with  the  node  label,  or  right  to  left  (-  orientation)  with  the  reverse

complement of the label. The edges connect either the left end or the right end of a node. A path

through a bidirected graph enters a node with an orientation from one end, traverses the node and

exits via an edge on the opposite end. If the node is connected at the opposite end, the path follows

the same orientation on the next node (Rautiainen and Marschall 2020). We first identify the putative

homologous regions to the probe sequences on the recreated scaffolds using DIAMOND (Buchfink

et  al.  2021).  It  allows  to  colour  the  nodes  in  the  bidirected  graph  by  the  probe  that  matched  the

underlying sequence. Each probe is endowed with its own colour. When several probes match the

same  path,  we  retain  the  best  matching.  Matching  is  measured  by  the  effective  coverage  metric

defined  as  the  product  of  the  fraction  of  the  probe  length  that  is  matched  and  the  gap-excluded

For Peer Review Only

sequence identity. Components that are not coloured are filtered out. Additionally, a minimum depth

threshold is inferred from the depth of the coloured nodes (by default, the 25th quantile). Components

whose nodes’ depth are all below the threshold are excluded. Each component can contain several

colours  corresponding  to  probes  of  different  loci.  Components  are  traversed  with  the  depth-first

search (DFS) algorithm. Exploration starts from a coloured node that corresponds to the rightmost

region of a scaffold that matches a probe. Since the probe is orientated 5’ to 3’, the matching sequence

on the node comes from the same strand. This determines which of the ‘+’ or ‘-’ corresponds to the

5’ to 3’ direction and provides the orientation to follow during the search. The DFS rummages through

the graph, extending a path by following an orientation and a colour, while ignoring loops, for as long

as a termination criterion is not met. A natural criterion is the addition to the path of a terminal node.

379 Moreover, a counter records the cumulative sequence length added to the path after leaving a coloured

380

381

382

383

node. The counter is activated when the search encounters an uncoloured node that could correspond

to  divergent  exons  or  to  introns  not  matching  any  probe  with  DIAMOND.  The  search  terminates

when the counter exceeds a threshold, which is set as twice the median insert size of the sample’s

paired-end reads. Finally, path extension also ends when the DFS passes through a node that displays

http://mc.manuscriptcentral.com/systbiol

12

384

385

386

387

388

389

390

391

392

393

394

395

396

397

398

399

400

401

402

403

404

405

406

407

408

409

410

411

412

413

414

415

416

417

418

Systematic Biology

Page 14 of 79

a different colour from the one that is being followed. In this case, the returned path encompasses all

nodes from the starting node to the last node coloured by the probe. Subpaths contained in longer

paths are discarded. Because the DFS returns all possible paths that correspond to our search criteria,

some of these paths might not be supported by read information, and therefore could assemble reads

from different genes into chimeric sequences. However, chimeras that contradict read information

should be filtered out by SAUTE given sufficient read coverage (see discussion below).

Description of the pipeline (steps in Fig. 1 are underlined)

producing a clean reads dataset per sample (cp cleaning).

Preprocessing.—Sequence reads are processed (trimming) to trim sequencing adapters, low-quality

successive non-overlapping ORFs into the longest possible translation (ORFs finding).

bases, poly‐N sequences, poly-G and poly-X tail, and remove low complexity reads with fastp (Chen

Probe translation.—Probe nucleotide sequences are searched for open reading frames (ORFs) with

orfipy (Singh and Wurtele 2021). When several ORFs are reported, NextPyper attempts to collate

2025). From the surviving pair-reads, we compute the median insert size. Plastid reads are filtered

out by mapping on five reference plastomes covering the breadth of the angiosperms clade (or on user

provided  plastomes);  pair-reads  that  map  to  the  references  with  minimap2  are  discarded,  thus

For Peer Review Only

SATs  assembly.—Pre-processed  reads  are  de  novo  assembled  with  MetaSPAdes  without  error

correction,  and  a  read-length  heuristic  to  choose  kmers:  21,  45  and

𝐿¯
2 ± 10  are  used  as  kmers
(enforcing odd values), where 𝐿¯ is the mean read length. SATs per sample are generated as explained

above (SATs extension). Sequences outside a 20-60% GC content range are filtered out, as they likely

originated from bacterial contaminants (Fierst and Murdock 2017). Furthermore, reads are mapped

to the surviving SATs using minimap2, and coverM (Aroney et al. 2025) takes the properly paired

reads  to  compute  the  MetaBAT  depth  (Kang  et  al.  2015),  a  corrected  read  depth  measure  which

ignores flanking bases and skips reads with large mapping errors. SATs that display a coverage below

a user-defined threshold are eliminated. Translated probes are aligned to the remaining SATs with

DIAMOND in order to remove low similarity SATs (SAT filtering, Inter-SATs) .

SATs expansion.—For each sample, its own reads are used to generate the SATs for SAUTE. The

user can perform the whole assembly using only these reads when running in the no-interseeds mode.

NextPyper  offers  two  additional  modes  for  extending  the  SATs  set.  We  reasoned  that  in  a  given

sample homoeologs that failed to assemble during the SAT de novo assembly step might have been

properly recovered in another sample. A case in point would involve a difficult to assemble polyploid

http://mc.manuscriptcentral.com/systbiol

13

Page 15 of 79

Systematic Biology

419

420

421

422

423

424

425

426

427

428

429

430

431

432

433

434

435

436

437

439

440

441

442

443

444

445

446

447

448

449

450

451

452

453

SAUTE  de  novo  assembly  and  filtering.—For  each  sample,  we  perform  a  SATs-guided  assembly

(SAUTE assembly). When loci induce tribbles (tribble detection), their reads are reassembled with

438 more  stringent  parameters  (tribble  reassembly)  and  if  the  tribbles  persist,  we  cap  the  number  of

that can be resolved by the SATs from its diploid parental lineages. Therefore, by merging the SATs

from different samples, we could improve the recovery even for high-level polyploids. The first mode,

called all-inseeds, produces the largest SAT set by pooling SATs from all the samples, clustering

them with VSEARCH (Rognes et al. 2016) and adding their centroids to the SATs in each sample

(SATs clustering). Because the runtime of SAUTE increases dramatically with the size of the SAT

set, this mode is only practical for a moderate number of samples (up to 80, but this upper threshold

is highly dependent on the divergence levels). The second mode, called sister-interseed, selects for

each sample the most closely related samples. For a given sample, we check every VSEARCH cluster

that contains its sequences and assess which other samples are co-occurring. Every sample gets a

point for clustering together with the focal sample. Because clusters are grouped by loci, at most a

single point is awarded per locus. Summing up the points, the samples are ranked according to their

co-clustering with the focal sample. We select the samples co-occurring in at least 50% of loci and

obtain the clusters containing these samples. We then extract the centroid sequences and add them to

the SATs of the focal sample (Inter-SATs). Finally, if the focal sample has no sequence at a given

locus, neither from its own reads nor from another sample’s, we complement its SATs set with the

probe sequences for that locus.

For Peer Review Only

variants  obtained  from  their  components  (variant  capping).  In  the  workflow,  we  refer  to  these

sequences as homologs. We cluster the homologs at 0.99 similarity with VSEARCH and select the

centroids for the next step (collapse alleles). Using the same battery of tools as for the SATs filtering,

homologs are filtered for GC/AT-rich sequences, low coverage sequences and low probe similarity

(homologs filtering). When dealing with multi-probe sets (e.g. A353), only the most similar sequences

are  adequate  for  inferring  conserved  exon-intron  boundaries.  Consequently,  the  best  amino-acid

probes  at  each  locus  are  selected  during  the  DIAMOND  analysis  using  the  effective  coverage.

Retained probes are the highest matching sequences for at least one sequence derived from a given

locus.

Exon-intron  boundary  detection.—Until  this  step,  NextPyper  operates  at  sample  level.  Once

assemblies are completed, the focus is shifted to the locus level. When several probes are associated

with a given locus, NextPyper determines the most closely related probe to all homologs. Miniprot2

(Li 2023) is used to align each probe to all sequences in a group. In order to filter out putative paralogs,

NextPyper discards sequences that display a lower identity in miniprot2 than a given threshold. Users

http://mc.manuscriptcentral.com/systbiol

14

Systematic Biology

Page 16 of 79

454

455

456

457

458

459

can select from several methods to define that limit. The threshold might be a single value applied

globally  as  a  user-defined  parameter,  or  be  sample-specific,  in  which  case  the  NextPyper  engine

determines  the  most  appropriate  threshold  based  on  DIAMOND  results  by  computing  the  gap-

excluded identity for the highest scoring homolog/probe alignments at the sample level. A histogram

of identity values is generated with NumPy (Harris et al. 2020) using the ‘auto’ option for determining

bin  size.  A  Gaussian  distribution  is  then  fitted  to  the  histogram  data  with  the  optimize.curve_fit

460 method of scipy (Virtanen et al. 2020). The threshold is set as the lowest bond within two standard

472 Multiple sequence alignment (MSA) generation.—For each set of overlapping sequences associated

461

462

463

464

465

466

467

468

469

470

471

473

474

475

476

477

478

479

480

481

482

483

484

485

486

487

deviations from the mean of the distribution. For each homolog, probes are ranked according to their

to the file name (split loci by region).

Once protein coding regions are identified on a homolog, NextPyper records their coordinates on the

probes  and  separates  non-overlapping  sequences,  which  means  that  for  a  given  locus,  several

sequence sets might be obtained. The start and end coordinate of the alignment on the probe are added

alignment score. The selected probe possesses the highest ranking score and serves as reference for

extracting the coding sequence portion of homologs that likely contain partial introns. In order to

precisely

identify

junctions,  NextPyper  uses  miniprot  boundary

scorer

(https://github.com/tomasbruna/miniprot-boundary-scorer),  that  parses  the  alignment  of  miniprot2

and scores introns, starts and stops, based on the local alignment quality around their boundaries.

exon-intron

For Peer Review Only

to a given probe, NextPyper produces three fasta files: the coding sequence in nucleotide (‘exon’),

the concatenation of exons and intron (‘genetig’) and the extension of genetig sequences with their

flanking  regions  (‘supercontig’).  These  files  are  then  processed  by  MAFFT  (Katoh  and  Standley

2013)  in  order  to  generate  the  final  MSAs  (region  MSA).  When  the  target  genes  contain  exons

separated by long introns, short-read sequencing typically fails to generate reads that can scaffold the

captured regions, thus producing highly fragmented assemblies (Ortiz et al. 2024). It is important to

point  out  that  unlike  other  target-capture  pipelines  (e.g.,  HybPiper,  Captus),  NextPyper  does  not

attempt to reconstruct full length genes by stitching together its putative fragments. This practice is

not adequate in presence of ohno/homoeologs, since ploidy multiplies the possible combinations of

fragments to stitch, and thus increases the risk of generating chimeric scaffolds. Moreover, we would

argue that even in diploids, the fusion of non-overlapping fragments should only be attempted after

verifying that the locus is paralog free.

Pipeline statistics computation.—NextPyper groups sequences per sample and obtains read coverage

information  by  mapping  the  clean  reads  using  minimap2.  Finally,  NextPyper  collects  relevant

http://mc.manuscriptcentral.com/systbiol

15

Page 17 of 79

Systematic Biology

488

489

490

491

492

493

494

statistics  (number  of  reads,  loci  recovered  and  median  sequences  per  locus  at  each  stage  of  the

pipeline) that provides a quick overview of the recovery efficiency across regions and samples.

Benchmarked pipelines

Among  the  numerous  computational  pipelines  that  process  target-capture  data,  we  have

selected HybPhaser and SORTER2 as members of the second family of tools that attempt to sort the

reads according to their genome of origin. From this family, we wanted to include PATÉ, but never

495 managed to properly install all of its dependencies. Additionally, we have tested HybPiper, which

does  not  really  fit  any  of  the  defined  families,  not  because  of  its  ability  to  recover  sequences  in

polyploids, but in order to provide a baseline to the benchmark. Finally, we have added Captus, a

newly developed alternative to HybPiper, which has the ability to retrieve all assembled sequences

that  correspond  to  a  locus.  Although  this  feature  was  designed  for  paralog  retrieval,  we  aimed  to

evaluate how it performs in polyploids. The selected tools are described below. Unless specified, we

kept default settings for each pipeline.

For Peer Review Only

HybPiper.—The  true  workhorse  for  analysing  target  capture  data  performs  reference  mapping  to

preselect all the reads that match the probes, in order to speed up the de novo assembly with SPAdes.

HybPiper uses the package EXONERATE (Slater and Birney 2005) to identify contigs that align to

the translated probe, trims the contigs to the boundaries of the probe and discards contigs spanning

<65%  of  the  length  of  the  target  exon.  If  genes  consist  of  multiple  exons,  assembled  contigs  are

508 mapped onto the target gene and concatenated to generate a complete gene sequence called “stitched

contig” (formerly called ‘supercontigs’ in HybPiper v. 1 see Jackson et al. 2023). Stitching is only

executed in absence of multiple contigs containing long coding sequences that are putative paralogs.

However, we could envisage fragmented assemblies in low read coverage conditions where genes are

covered by partial assemblies from different homoeologs without any contig overlap. In such a case,

HybPiper  could  incorrectly  infer  a  paralogy-free  scenario  that  would  justify  contig  stitching.  We

investigated this potential effect on the production of chimeric scaffolds by comparing the assemblies

with  and  without  activating  the  stitching  function  (--no_stitched_contig).  The  HybPiper  v2.3.2

‘assemble’ module was run using BLASTx (Camacho et al. 2009) to map reads to the translated target

sequences.  The  mapped  reads  were  assembled  de  novo  using  SPAdes,  with  a  coverage  cutoff  (--

cov_cutoff) of 6× for single allele datasets instead of the default threshold of 8× in order to cope with

the  lowest  coverage  simulations.  We  kept  the  sequence  identity  threshold  for  the  EXONERATE

alignment to the default value of 55 %, which in real data would guarantee the report of many off-

target paralogous sequences. The modules ‘stats’, ‘retrieve_sequences’ and ‘paralog_retriever’ were

run with default settings. The ‘paralog_retriever’ command was used to recover putatively paralogous

http://mc.manuscriptcentral.com/systbiol

16

496

497

498

499

500

501

502

503

504

505

506

507

509

510

511

512

513

514

515

516

517

518

519

520

521

522

523

524

525

526

527

528

529

530

531

532

533

534

536

537

538

539

540

542

543

544

546

547

548

549

550

551

552

553

554

555

556

557

Systematic Biology

Page 18 of 79

sequences  that  have  a  high  similarity  to  the  probe,  which  could  also  be  used  to  retrieve

ohno/homoeologs. The ‘paralogs_all’ folder generated with this command contains all contigs at least

75%  in  length  of  the  reference  sequence.  Supercontigs  and  paralogs  were  retrieved  for  the

benchmarking.

Captus.— The Captus pipeline (Ortiz et al. 2024) is designed to analyse and integrate a range of high-

throughput  sequencing  data  types,  including  sequences  generated  from  target  capture,  RNA-Seq,

genome  skimming,  and  high-depth  whole  genome  sequencing.  It  is  composed  of  four  modules

controlling read cleaning and assembling, scaffold to loci assignment, paralog filtering and alignment

building. Raw reads cleaning is performed by BBDUK from BBTOOLS (https://bbmap.org), which

removes  adaptors,  low  quality  reads  and  leading  and  trailing  bases  with  low  PHRED  scores.  The

clean  reads  are  assembled  with  MEGAHIT,  a  de  novo  assembler  designed  for  large  and  complex

535 metagenomics data. Captus uses the package Scipio (Hatje et al. 2011) to perform protein extraction

from  the  scaffolds  against  the  probes  either  as  amino  acid  sequences  or  as  coding  sequences  in

nucleotides. Scipio corrects frameshifts and analyses splice patterns in order to predict the exon-intron

boundaries  and  can  cope  with  loci  assembled  over  multiple  contigs  in  fragmented  assemblies.

Scaffolds that match the probe sequences above user-defined minimum identity and sequencing depth

threshold are all retrieved. If several matches are found for a single target locus, they are ranked from

541 most to least similar and complete as compared to the probe sequence. In default settings, Captus

concatenates  partial  matches  to  a  target  probe  that  are  scattered  across  multiple  contigs  if  their

structure  and  overlap  are  compatible  and  if  they  share  the  same  rank.  Finally,  alignments  are

performed with MAFFT. When running Captus, we modified the default Scipio settings in order to

545 maximise  homoeolog  retrieval:  minimum  identity  percentage  to  the  reference  proteins  of  60%  (--

For Peer Review Only

nuc_min_identity)  and  increased  paralog  tolerance  to  1000  (--paralog_tolerance)  which  should

disable  paralog  filtering  based  on  similarity  to  the  probe.  We  did  not  execute  the  last  step  of  the

pipeline that gathers all the extracted sequence across the samples and builds a FASTA file per marker

by disabling features that generate alignments (--collect_only) and remove paralogs (--max_paralogs

-1). We tested the effect of joining distinct contigs on the production of chimeric sequences by turning

on and off the --disable_stitching flag. To the best of our knowledge, Captus has never been applied

in the frame of polyploidy studies. From an analytical point of view, the workflows implemented in

Captus  and  HybPiper  largely  overlap,  although  they  deploy  distinct  technical  solutions.  Both

pipelines have been compared on their ability in recovering complete HybSeq sequences obtained

with custom probes for samples from the genus Thladiantha (Cucurbitaceae) and on simulated data

(Raza et al. 2023). Captus showed superior performances in terms of number of recovered loci and

sequence  recovery  length.  Moreover,  when  dealing  with  supernumerary  copies,  Captus  seems  to

http://mc.manuscriptcentral.com/systbiol

17

Page 19 of 79

Systematic Biology

558

559

560

561

562

563

564

565

566

567

568

569

570

571

572

573

574

575

576

577

578

579

580

581

582

583

584

585

586

587

588

589

590

591

592

HybPiper.

The pipeline starts by performing reference mapping with BWA (Li and Durbin 2009) and

return all copies that pass its filters, whereas in HybPiper some of the SPAdes scaffolds are apparently

removed even when asked to retrieve all paralogs. Consequently, Captus could be an improvement

over  HybPiper  for  obtaining  a  large  complement  of  ohno/homoeologs  in  target  capture  data  and

therefore was included in our benchmark. Among the possible outcomes of the pipeline, we included

the concatenation of exons, introns and flanking regions (genes_flanked) in the benchmark.

HybPhaser.—Built as an extension to the de novo assembly of HybPiper, HybPhaser v2.0 consists of

a  collection  of  Bash  and  R  scripts  arranged  into  a  workflow  that  aims  to  detect  hybrids  in  target

capture data sets and phase reads into parental lineages. Several modules compute the following steps:

(1) assessment of heterozygous sites in assembled sequences from HybPiper to remove paralogs and

detect putative hybrid accessions; (2) selection of representative samples of major clades that could

be involved in hybridisation; (3) phasing of potential hybrids identified in (1) by mapping their reads

against  the  potential  unphased  parental  samples;  (4)  de  novo  assembly  of  phased  reads  using

For Peer Review Only

to  select  suitable

reference

flags a locus as containing paralogs when it displays an unusually high proportion of SNPs compared

to  other  loci.  Reads  from  paralog  free  loci  that  show  the  highest  heterozygosity  are  identified  as

candidate hybrids. Hybrid/allopolyploid samples contain reads from divergent parental clades, which

can be detected by mapping sequence reads to multiple references simultaneously. If the references

are chosen carefully, reads from hybrid/allopolyploid samples will associate with parental clades. The

onus

is  on

the  user

for  phasing.  BBSplit

(BBMap;

https://sourceforge.net/projects/bbmap/)  is  used  to  map  reads  simultaneously  to  the  indicated

reference clades and record the proportion of reads matching them. Reads of diploid samples with

non-hybrid  origin  are  expected  to  map  to  a  single  clade  reference,  whereas  the  reads  of

hybrid/allopolyploids  samples  should  map  to  one  or  several  clades,  depending  on  the  parental

divergence  levels.  Phasing  is  performed  by  separating  the  reads  associated  with  different  clades.

Phased reads sets are then passed to HybPiper for de novo assembly and exon extraction in order to

construct sequences resembling parental haplotypes. The shortcomings of this approach have been

highlighted in the original publication. In brief, phasing is expected to be effective when the dataset

contains samples closely related to the parental lineages, that would enable efficient read mapping.

Conversely,  phasing  would  be  impaired  if  the  reference  accessions  for  mapping  were  poorly

assembled, which would result in shorter sequences and low locus coverage. By design, HybPhaser

is  not  capable  of  recovering  ohnologs.  It  has  been  successfully  applied  to  infer  the  parentage  of

allotetraploid species (e.g. Masters et al. 2024; Mohn and Yang 2026). Because HybPhaser requires

decisions from the investigator during runtime, it is not amenable to batch computing, and thus could

http://mc.manuscriptcentral.com/systbiol

18

593

594

595

596

597

598

599

600

601

602

603

604

605

606

607

608

609

610

611

612

613

614

615

616

617

618

619

620

621

622

623

624

625

626

627

Systematic Biology

Page 20 of 79

not  be  included  in  our  grid  test  for  ploidy,  reference-target  divergence  and  sequencing  depth  in

simulated data. Consequently, we have evaluated it at the tree depth that would be relevant in many

biological applications — i.e., for a tree depth of 10 Myr and a read depth of 100×. We assembled

the sequences from the simulated reads with HybPiper, selecting all polyploids as putative hybrids

and all diploids as putative parental lineages.

SORTER2 (SORTER2-Toolkit v2.0).— This pipeline aims to resolve multiple gene copies (paralogs,

homoeologs or introgressed alleles) from target capture datasets with an allele phasing approach. In

case of allopolyploids, it attempts to assign the phased copies to their putative progenitors, if these

putative parents are present in the dataset. The pipeline consists of three stages: (1) Raw paired-end

reads are trimmed with TrimGalore (https://github.com/FelixKrueger/TrimGalore) and assembled de

novo  with  SPAdes.  Scaffolds-locus  correspondence  is  identified  by  mapping  the  assembled

sequences to the probes with BWA. For each locus/sample combination, scaffolds are clustered with

USEARCH  (Edgar  2010)  at  99%  identity  in  order  to  collapse  heterozygous  variants  into  a  single

consensus sequence that might originate from allelic variants, highly similar paralogs and sequencing

to

identify  sets  of  sequences

For Peer Review Only

errors. At each locus, consensus sequences are further clustered across accessions at a lower identity

(i.e.,  70-90%),

in  order

that  correspond

to

the  same

paralog/homoeolog/contaminant  group.  (2)  It  processes  diploid  accessions  separately  in  order  to

resolve bi-allelic haplotypes. Trimmed reads are mapped with BWA to the consensus sequences and

alleles  are  phased  with  SAMtools  phase.  (3)  It  focuses  on  the  allopolyploids  and  performs  allele

phasing as in the second stage. The phased sequences are then assigned to the diploid alleles (putative

progenitors) using the USEARCH algorithm at a 90% minimum similarity threshold. The pipeline

was designed to be applicable to allopolyploids of high-level ploidy, but has so far only been applied

to  tetraploid  samples.  It  has  been  instrumental  in  separating  the  homoeologous  sequences  and

identifying putative extant and extinct parental lineages in allotetraploids ferns (Mendez-Reneau et

al. 2023; Sigel et al. 2025). Phased orthologs obtained after running the stage2 script were included

in the benchmark.

Simulating a diploid-polyploid complex

To  investigate  how  the  nature  of  input  sequences  and  pipeline  parameters  affect

ohno/homoeolog recovery, we simulated nucleotide sequence data. We implemented a grid test where

we  assessed  the  joint  impact  of  sequencing  depth,  reference-target  divergence,  number  of

ohno/homoeologs per taxon and divergence between ohno/homoeolog sequences. In order to generate

gene trees, we relied on a published surrogate genome tree of the polyploid-rich Fumariaceae plant

family that forms a near perfect polyploid series with ploidal levels ranging from 2x to 14x. A genome

http://mc.manuscriptcentral.com/systbiol

19

Page 21 of 79

Systematic Biology

628

629

630

tree is an ultrametric multilabeled phylogeny where tips represent homoeologous subgenomes. Such

tree corresponds to an ‘unfolded’ network-like species phylogeny, wherein reticulations originated

from  polyploidization  events  (Bertrand  et  al.  2015).  Because  the  tree  was  obtained  from  a  single

631 marker, it is only a partial and most likely inaccurate representation of the genome evolution in this

632

633

634

635

636

637

638

639

640

641

642

643

644

645

646

647

648

649

650

651

652

653

654

655

656

657

658

659

660

661

662

family.  Yet,  it  serves  as  a  plausible  template  for  our  simulation.  We  pruned  the  outgroups  and

removed ingroup taxa for which the whole complement of homoeologous subgenomes according to

known  ploidy  was  not  recovered.  The  modified  tree  contained  36  taxa,  7  diploids,  a  single

autopolyploid (tetraploid) and allopolyploid taxa that consist of 13 tetra-, 8 hexa-, 3 octa-, 3 deca-

and one dodecaploid (see Fig. S2). It must be pointed out that our simulated sequence forms a perfect

0.5, 1.0, 1.5, 2.0, 3.0, 5.0, 7.0, 10.0, 20.0, 30.0, 40.0 and 50.0 Myr. From the A353 probe set, we

selected the data from Arabidopsis thaliana to serve as ancestral exonic sequences. After removing

subgenomes joined in polyploid genomes, we scaled the 12.9 million years (Myr) tree to depths of

polyploidization  series  with  all  polyploids  obtained  from  a  combination  of  diploid  genomes.

However, because of nested polyploidizations some higher allopolyploids possess several, derived,

copies  of  the  same  diploid  genome.  In  order  to  test  the  impact  of  sequence  divergence  between

For Peer Review Only

in  DendroPy

implemented

(Sukumaran

the shortest sequences and those with ambiguous nucleotides, 333 sequences remained. Each probe

was  translated  with  orfipy  and  we  retained  the  longest  ORFs.  We  employed  the  Kingman  neutral

coalescent

process

and  Holder

2010)

(contained_coalescent_tree  method)  to  evolve  gene  trees  within  the  genome  tree.  The  effective

population size was adjusted so that for each simulated gene tree, its length corresponded to 0.01

coalescent unit, thus generating moderate levels of gene tree variability. For each probe-tree length

combination,  we  simulated  a  single  gene  tree,  with  one  allele  per  subgenome.  Within  the  exonic

ancestral sequences, we inserted introns that were simulated as random nucleotide sequences with

split every 225 nucleotides (nt), corresponding to 75 aa, to include a [150-200] nt long intron. The

operation  added  at  least  one  intron  to  270  probe  sequences.  For  each  probe,  gold  standard

Biopython (Cock et al. 2009) and inserted in probes longer than 150 amino-acids (aa): ORFs were

ohno/homoeolog  sequences  (GS)  were  simulated  with  Pyvolve  (Spielman  and  Wilke  2015).  We

evolved  the  ancestral  exons  and  introns  separately  along  the  same  gene  tree,  with  two  different

substitution rates. For exons, gene trees in year unit were converted into substitution unit, by scaling

with fixed substitution rate of 1.5 × 10⁻⁸ substitutions/site/year, derived from Chs and Adh genes in

Arabidopsis  thaliana  (Koch  et  al.  2000).  For  introns,  we  doubled  the  substitution  rate.  Codons  in

exons were simulated with the GY mechanistic codon model, with a transition:transversion ratio of

0.5. Introns were simulated with a HKY model, stationary frequencies sampled from a flat Dirichlet

prior and a transition:transversion ratio of 1. From the GS, we generated synthetic 150 bp paired-end

reads  in  fastq  format  with  a  Q30  quality  score  that  imitate  Illumina  sequencing  using  NGSNGS

http://mc.manuscriptcentral.com/systbiol

20

663

664

665

666

667

668

669

670

671

672

673

674

675

676

677

678

679

680

681

682

683

684

685

686

687

688

689

690

691

692

693

694

695

696

697

Systematic Biology

Page 22 of 79

(Henriksen et al. 2023) with coverage levels of 6, 10, 20, 30, 50, and 100×. Modelling short-reads

directly from the simulated homoeologs ensured that each subgenome received a similar coverage.

The mean probe-to-scaffold distance and the mean distance between homoeologous copies within

each taxon were computed using the uncorrected (p) distance implemented in Goalign (Lemoine and

Gascuel 2021), which best correlates to the propensity of baits to bind to target DNA (Hedtke et al.

2013). We further assumed that p-distances between homoeologs within a given sample would better

correlate  with  their  propensity  for  separation  during  assembly  than  distances  obtained  from  more

complex substitution models.

Because exons and introns received the same coverage, given enough reads the two regions

should be co-assembled as a single locus from paired reads. We refer to this synthetic data as the

continuous dataset. The synthetic dataset derived from A353 probes, benchmarked the pipelines in

ideal conditions, that is in the absence of off-target reads and introns that could not be bridged using

pair information. Yet, these settings do not mirror empirical conditions where a large proportion of

probes contain long introns that produce fragmented assemblies. We tried to emulate these conditions

with two additional sets of simulated data. For each tree-depth we selected 100 gene trees from the

continuous simulation. We then simulated for each gene two 450 nt long exons for the single-split

dataset  and  three  exons  for  the  double-split  dataset.  Ancestral  sequences  were  assembled  out  of

random codon motifs and evolved along the same gene trees as in the continuous simulation. These

two datasets with clearly separated exons that could in theory not be concatenated, were also designed

For Peer Review Only

Simulation  scoring.—Categorisation  of  the  benchmarked  assemblies  was  performed  first  at  the

scaffold  level  and  then  at  the  locus  level.  At  the  scaffold  level,  chimeric  polyploid  scaffolds  that

originated from the co-assembly of reads from distinct homoeologs were detected and filtered out

with the VSEARCH reference-based chimera detection, using the GS as reference. We reported the

amount of remaining sequences as a percentage of the total pool of recovered sequences under the

non-chimeric  category.  At  the  locus  level,  the  surviving  scaffolds  were  queried  against  the  GS

to test for the presence of chimeric sequences due to contig stitching in HybPiper and Captus.

sequences, which served as simulation templates for reads with Magic-BLAST (Boratyn et al. 2019),

turning  off  spliced  alignments.  Magic-BLAST  was  selected  as  a  sensitive  aligner  capable  of

comprehensively matching all the scaffolds to the GS. We assigned each scaffold to the GS with the

best  hit  score,  allowing  for  multiple  assignments  if  the  GS  hits  have  a  tied  maximum  score.  We

established different aims for the continuous simulation and the split simulations. In the former case,

the  gold  standard  included  both  exons  and  introns  evaluating  the  pipelines’  ability  to  use  pair

information to recover the whole loci from ‘supercontigs’. In the later case, we focused on the exons

and measured the pipelines’ aptitude for recovering all exons from a given locus. Categories for each

http://mc.manuscriptcentral.com/systbiol

21

Page 23 of 79

Systematic Biology

707 missing, if the GS fell in none of the above categories.

698

699

700

701

702

703

704

705

706

708

709

710

711

712

713

714

715

716

717

718

719

720

721

722

723

724

725

726

727

728

729

730

731

732

GS were established as follows: (i) unique, if the GS was matched with a single scaffold of at least

97% similarity and >70% of the GS length. (ii) duplicated, same similarity and coverage criteria as

for the previous category, but the GS was matched by more than a single scaffold. (iii) fragmented

success, if the GS was hit by several non-overlapping scaffolds which taken together have at least

97% similarity and span more than 70% of the GS length. This category corresponds to a gene that

has  been  fragmented  but  the  sum  of  the  fragments  is  sufficiently  long  to  be  exploitable  in  a

phylogenetic analysis. (iv) fragmented fail, if the GS was hit by at least one scaffold but did not meet

the  identity  or  coverage  thresholds  adopted  for  the  above  categories.  It  would  correspond  to  low

identity  paralogous  sequences  or  partial  recoveries  unsuitable  for  phylogenetic  inferences.  (v)

We assessed the performances of our pipeline with an empirical dataset, consisting of publicly

sections Schizeilema and Stilbocarpa (Apiaceae) that are mostly endemic to New Zealand. The taxon

available data captured with the A353 bait set, that focused on a small group of plant species forming

a polyploid series from the Azorella genus (Ning et al. 2026). This dataset was selected in order to

demonstrate the performance of NextPyper in a setting when several probes were available at each

locus. Indeed, here we could process the data with the A353 set (6-18 probes per locus) that was

complemented by the Mega353 set (17-373 probes per locus). Moreover, as many Azorella species

were  represented  by  multiple  samples,  we  could  evaluate  how  the  inclusion  of  several  accessions

from  the  same  polyploid  species  would  improve  the  quality  of  the  SAT  set  used  by  SAUTE  and

impact homoeolog recovery. We benchmarked NextPyper on a dataset of 127 individuals from 19

species  comprising  diploid  and  allopolyploid  taxa  (species,  subspecies,  or  varieties)  in  Azorella

Empirical dataset

For Peer Review Only

set  included  two  diploid  outgroups  species,  and  within  the  ingroup,  2  diploids,  8  tetraploids,  7

hexaploids  and  one  decaploid.  The  study  aimed  to  clarify  the  evolutionary  origins  of  polyploids,

resolve species relationships, and assess the biogeography of the New Zealand Azorella species. We

produced two datasets: A small set including a single individual per species except for the decaploid

that was represented by two individuals, and a large set, which corresponds to all 127 individuals

from the original study (up to 20 individuals per species). We used the Mega353 target file as probe

sequences in NextPyper. We assessed the three different methods for generating SATs for SAUTE,

namely the no-interseeds mode that do not complement the seed set for individual samples with the

seeds  from  other  samples,  the  sister-interseeds  mode  that  complements  with  seeds  from  the  most

closely related samples, and the all-interseeds that pools the seeds from all samples. All three modes

were tested in the small dataset, whereas we only evaluated the effect of the first two modes in the

large set due to computational constraints. Furthermore, we investigated how capping the number of

http://mc.manuscriptcentral.com/systbiol

22

Systematic Biology

Page 24 of 79

733

734

735

sequences derived from each tribble by half the ploidal level would affect the assembly. Capping was

implemented while running NextPyper with the sister-interseeds mode for both datasets. Finally, the

small dataset allowed us to benchmark our two solutions to the tribble problem: Making the assembly

736 more strict (by tweaking the most relevant parameters, k-mer size and the required SAT coverage),

737

and isolating and reassembling the tribblesome components (see details in additional materials and

738 methods).

742 We cropped poorly aligned sequence ends  and removed sequences that were too divergent or too

747 MSAs. Alignments were split into putative paralogous groups by chopping internal branches longer

739

740

741

743

744

745

746

748

749

750

751

752

753

754

755

756

757

758

Genome tree reconstruction for the small dataset is detailed in the Supplementary material. In

brief,  exonic  alignments  generated  by  NextPyper  were  filtered  for  sequence  size  (>100  nt)  and

number (>30 sequences). Alignments generated with MAFFT were sanitized using standard tools:

short with CIAlign (Tumescheit et al. 2022), then trimmed gappy sites with ClipKit (Steenwyk et al.

2020).  Preliminary  multi-labelled  bifurcating  gene  trees  (MUL-trees)  were  obtained  with

VeryFastTree (Piñeiro and Pichel 2024). Abnormal long branches within the ingroup were detected

with TreeShrink (Mai and Mirarab 2018) and their corresponding sequences were removed from the

For Peer Review Only

phypartspiecharts.py

conflict

with

and

than the threshold in their corresponding gene trees. Supernumerary copies were randomly discarded

in order to adjust homoeologs number in each alignment to the known ploidal levels. We obtained

283 alignments containing at least 20 sequences that were longer than 100 nt. After realignment, the

phasing of gene copies across loci into subgenomes was performed within the Bayesian framework

with  the  homologizer  method  (Freyman  et  al.  2023)  in  RevBayes  (Höhna  et  al.  2016).  From  the

phased alignments, the final MUL-trees were constructed with IQ-TREE 2 (Minh et al. 2020). The

subgenome tree was inferred with ASTRAL-Pro 3 (Zhang et al. 2025). We calculated both the number

of concordant and discordant bipartitions on each node of the subgenome tree and used a minimum

bootstrap threshold of 50% to keep only well supported nodes for conflict evaluation. We visualized

concordance

and

(https://github.com/mossmatters/phyloscripts).

minorityreport.py

http://mc.manuscriptcentral.com/systbiol

23

Page 25 of 79

Systematic Biology

For Peer Review Only

759

760

761

762

763

FIGURE 3. Simulation results for the benchmarked pipelines at a shallow tree-depth of 0.5 Myr for the

continuous dataset. The mean probe to sequence p-distance was 0.9955 (SD = 0.0047). Percentage

recovery with standard deviation is reported for each ploidy across different read coverage levels.

http://mc.manuscriptcentral.com/systbiol

24

764

765

766

767

768

769

770

771

772

Systematic Biology

Page 26 of 79

The  first  non-chimera  category  reports  the  amount  of  surviving  scaffolds  after  the  VSEARCH

chimera filtering step. The remaining categories compute the percentage of recovered loci, given the

surviving scaffolds. Loci are categorized as unique, duplicated, fragmented success, fragmented fail

and missing according to how they are matched by the scaffolds in Magic-BLAST. See the main text

for a description of the categories.

Alt text: Simulation results for the benchmarked pipelines at a shallow tree-depth of 0.5 Myr  for the

continuous dataset. Percentage recovery with standard deviation is reported for each ploidy across

different read coverage levels.

For Peer Review Only

http://mc.manuscriptcentral.com/systbiol

25

Page 27 of 79

Systematic Biology

For Peer Review Only

773

774

775

FIGURE 4. Simulation results for the benchmarked pipelines at a tree-depth of 3.0 Myr. The mean

probe to sequence p-distance was 0.9729 (SD = 0.0114) (see Fig. 3 for details).

http://mc.manuscriptcentral.com/systbiol

26

Systematic Biology

Page 28 of 79

776

777

778

Alt text: Simulation results for the benchmarked pipelines at a shallow tree-depth of 3.0 Myr  for the

continuous dataset. Percentage recovery with standard deviation is reported for each ploidy across

different read coverage levels.

For Peer Review Only

779

http://mc.manuscriptcentral.com/systbiol

27

Page 29 of 79

Systematic Biology

FIGURE 5. Simulation results for the benchmarked pipelines at a tree-depth of 10.0 Myr. The mean

probe to sequence p-distance was 0.9128 (SD = 0.0216). Notice that this plot contains HybPhaser for

the 100× coverage (see Fig. 3 for details).

Alt text: Simulation results for the benchmarked pipelines at a shallow tree-depth of 10.0 Myr  for

the continuous dataset. Percentage recovery with standard deviation is reported for each ploidy across

different read coverage levels.

780

781

782

783

784

785

786

For Peer Review Only

http://mc.manuscriptcentral.com/systbiol

28

Systematic Biology

Page 30 of 79

For Peer Review Only

787

788

789

790

791

FIGURE  6.  Simulation  results  for  the  benchmarked  pipelines  at  a  tree-depth  of  30.0  Myr    for  the

continuous dataset. The mean probe to sequence p-distance was 0.7665 (SD = 0.0280) (see Fig. 3 for

details).

http://mc.manuscriptcentral.com/systbiol

29

Page 31 of 79

Systematic Biology

792

793

794

795

796

797

798

799

800

801

802

803

804

805

806

807

808

809

810

811

812

813

814

Alt text: Simulation results for the benchmarked pipelines at a shallow tree-depth of 30.0 Myr  for

the continuous dataset. Percentage recovery with standard deviation is reported for each ploidy across

different read coverage levels.

We benchmarked NextPyper along HybPiper, Captus, HybPhaser and SORTER2 against a

collection of synthetic and empirical datasets.

RESULTS

target to probe genetic distance on the recovery rate. Categorisation proceeded in two steps.

We explored the interaction of read coverage, sequence divergence between homoeologs and

First as a scaffold-centric assessment: We identified chimeric sequences that have originated from

the  co-assembly  of  several  homoeologs.  The  non-chimera  category  represents  the  proportion  of

scaffolds not recognised as chimeric. The second step was centered on the gold standard sequence

centric: It assigned non-chimeric scaffolds to the GS copies from which reads have been simulated.

Gene copies were then categorised: A copy recovered with a high sequence similarity as a single long

contig was deemed unique, or duplicated if recovered as several long overlapping sequences. In case

of short overlap between the recovered sequences, the gene copy was categorised either as fragmented

success if it was largely covered or fragmented fail in case of lower sequence coverage. If sequence

divergence  between  ground-truth  and  all  scaffolds  was  too  large  or  if  the  gene  was  insufficiently

Synthetic datasets without large introns

For Peer Review Only

setting.  The  line  plots  for  the  remaining  tree  depths  can  be  found  in  the  supplementary  material

We are showing line plots for four tree-depths (1, 3, 10 and 30 Myr) for the continuous locus

covered by short scaffolds, the copy was categorised as missing.

http://mc.manuscriptcentral.com/systbiol

30

Systematic Biology

Page 32 of 79

815

together  with

the

plots

including

a

one-split

and

two-split

simulations.

For Peer Review Only

FIGURE 7. Heatmap depicting the comparative performance of HybPiper in recovering simulated loci

across different ploidal levels, read coverages and tree-depths. We report the sum of the successful

categories  (unique,  duplicated,  fragmented  success,  i.e.,  the  most  relevant  categories  for  a

phylogenetic analysis).

Alt text: Heatmap depicting the comparative performance of HybPiper in recovering simulated loci

across different read coverages and tree-depths.

http://mc.manuscriptcentral.com/systbiol

31

816

817

818

819

820

821

822

Page 33 of 79

Systematic Biology

For Peer Review Only

FIGURE 8. Heatmap depicting the comparative performance of Captus (see Fig. 7 for details).

Alt  text:  Heatmap  depicting  the  comparative  performance  of  Captus  in  recovering  simulated  loci

across different read coverages and tree-depths.

823

824

825

826

http://mc.manuscriptcentral.com/systbiol

32

Systematic Biology

Page 34 of 79

For Peer Review Only

FIGURE 9. Heatmap depicting the comparative performance of SORTER2 (see Fig. 7 for details).

Alt text: Heatmap depicting the comparative performance of SORTER2 in recovering simulated loci

across different read coverages and tree-depths.

827

828

829

830

http://mc.manuscriptcentral.com/systbiol

33

Page 35 of 79

Systematic Biology

For Peer Review Only

FIGURE 10. Heatmap depicting the comparative performance of NextPyper (see Fig. 7 for details).

Alt text: Heatmap depicting the comparative performance of NextPyper in recovering simulated loci

across different read coverages and tree-depths.

As a general observation, genes included in the duplicated category originated mostly from

SORTER2,  because  the  pipeline  proceeds  with  the  allele  phasing  step  even  in  the  absence  of

heterozygous sites, which ends up producing two identical alleles. A simple filtering step by identity

would remediate this flaw. Consequently, when interpreting the amount of unique gene, which shows

the highest quality recovery, a fair comparison of SORTER2 with the other pipelines would sum its

unique  and  duplicated  values.  In  general,  with  increasing  coverage,  the  pipelines  successfully

recovered a higher proportion of homoeologs (missing + fragmented fail decreased), although there

were a few instances where the converse was observed, particularly at low tree depths and higher

ploidies. It is noteworthy that NextPyper stood out as the most impervious to this undesirable effect.

NextPyper also managed to recover the largest number of full-length sequences as demonstrated by

the low amount of fragmented fail genes at read coverage above 20× at any tree-depth. The grid test

http://mc.manuscriptcentral.com/systbiol

34

831

832

833

834

835

836

837

838

839

840

841

842

843

844

845

846

847

848

849

850

851

852

853

854

855

856

857

860

861

862

863

864

865

866

867

868

869

870

871

872

873

874

875

876

877

878

Systematic Biology

Page 36 of 79

across ploidal levels and read coverage offers a synoptic perspective on the performances of each tool

with  variable  tree-depth  (see  Figs.  7-10).  There,  we  present  the  sum  of  the  successful  categories

(unique, duplicated, fragmented success) as a percentage of the total gene copies in each ploidy group.

Shallow tree-depth (Fig. 3).—The lowest tree-depth (0.5 Myr) models allopolyploid swarms where

distinct diploid species hybridise within a single population to produce triploids and then cross with

these triploid to generate tetraploids etc, in a process called cascading polyploidy elevation (Moritz

and Be 2011). Such swarms are characterised by variation between ohno/homoeolog copies that is on

858 most relevant categories (unique + duplicated). NextPyper and Captus harboured the highest level of

859 missing data as they did not report as many small fragments (fragmented fail) as the other tools. It is

par  with  allelic  divergence.  The  rate  of  chimeras  was  very  low,  partially  reporting  false  negative

errors  due  to  our  inability  to  identify  chimeric  sequences  in  absence  of  differences  between

subgenomes. Recovery of unique sequences was generally low, but steadily increased with additional

reads. At lowest read coverage (6×, 10×), SORTER2 dominated with about 40% of recovery for the

remarkable that SORTER2 was able to phase up to 38% of dodecaploids at 6× (Fig. 9), due to its

unique ability to phase alleles. Yet, its performance dramatically degraded with additional data and

plummeted to 25.6% for the maximum coverage because of the inflation of small fragments (Fig. 3).

This  indicates  that  the  low-coverage  successes  were  hiding  chimeric  scaffolds  and  that  chimera

detection does not perform well at this tree depth. Despite not being designed for such low subgenome

divergence, NextPyper was the second best tool, managing at 100× to recover 57.9% of sequences in

4x and 26.2% in 12x. HybPiper fared the worst overall with very poor scores, no more than 20%

recovery, even in diploids at the highest coverage.

For Peer Review Only

Low  tree-depths  (1.0,  1.5,  3.0  Myr)  (Fig.  4  and  supplement  S3,  S4).—These  settings  model

neopolyploids,  where  subgenome  divergence  barely  exceeds  allelic  divergence  and  read  linkage

information for phasing ohno/homoeologs is still scarce. The increased amount of chimeric sequences

is explained by a detection bias: Higher sequence divergence adds variants that inform the chimera

detection algorithm which in turn induces a lower rate of false negatives. NextPyper was the most

prone  to  produce  chimeric  sequences  up  to  50%  in  12x,  with  little  change  with  coverage.  This  is

partially  explained  by  the  fact  that  NextPyper  recovered  many  more  full  length  loci  than  the

competition,  which  instead  tended  to  produce  in  polyploids  highly  fragmented  assemblies  (see

fragmented fail in Fig. 4), chimera free but unexploitable for phylogenetic purposes. At the lowest

read depth only SORTER2 achieved non-marginal recovery with 43.2% of 4x and 18.6% of 12x. All

879 methods  benefited  from  higher  read  depth.  NextPyper  showed  the  highest  performance  gain  and

880 managed  at  100×  to  properly  assemble  81.2%  and  50.7%  of  4x  and  12x  respectively  that  mainly

http://mc.manuscriptcentral.com/systbiol

35

Page 37 of 79

Systematic Biology

881

882

883

884

885

886

887

originated from the unique category. SORTER2 was second in terms of overall performances. It is

interesting to note that the ability to correctly recover the higher ploidy sequences (6x and above)

attained a plateau at 20× for all pipelines except NextPyper. Indeed, a unique feature of NextPyper

was its recovery rate that positively correlated with read coverage at all ploidal levels across all tested

tree-depths.

Intermediate  tree-depths  (5.0,  7.0,  10.0,  15.0  Myr)  (Fig.  5  and  Fig.  S5-7).—Here,  we  modelled

888 mesopolyploids  in  which  homoeologous  chromosomes  are  already  differentiated  either  by  having

889

890

891

892

893

894

895

896

897

898

899

900

901

902

903

904

905

906

907

908

909

910

911

912

913

914

originated from the hybridisation of divergent parents or having sufficiently diverged since the time

of polyploidization. The prominent effect of the tree topology on the recovery rate was apparent from

the rising homoeolog divergence compared to previous tree-depths. Copy separation was contingent

on subgenome differentiation and on the length of the marker. This effect was most pronounced in

the Octa_C octaploid that integrated two pairs of closely related homoeologs. In this taxon, half of

the  homoeologs  were  always  missing  irrespectively  of  the  analytical  pipeline.  Interestingly,  the

pipelines showed a variable response to the effect of topology. SORTER2 was the most affected as

demonstrated by the large variation in recovery of unique and duplicated, whereas HybPiper was the

least sensitive, most likely due to its consistent poor recovery at any tree-depth. At coverage of 10×

and above, NextPyper recovered more unique copies in polyploids than the alternative pipelines. It

reached over 80% of recovery rate at 30× and higher, for trees deeper than 7.0 Myr (Fig. 5 and Fig.

S6-7).  Although  at  lower  tree-depths,  NextPyper  was  plagued  by  very  high  levels  of  chimeric

sequences, the grid test reached a region of the parameter space where given enough read coverage

the rate of chimeric sequences was below 25% on par with the other pipelines (e.g., above 10× in Fig.

For Peer Review Only

5). Similarly to the low tree-depths simulations, Captus’ rate of chimeric sequences does not improve

with additional reads. Interestingly, at coverage above 10×, Captus managed a near comprehensive

assembly of all diploid sequences (one sequence was impossible to obtain in any simulation), even

for the seven shortest that always resisted NextPyper across all read coverages and tree-depths. As

before, SORTER2 recovered the most genes from the successful categories at the lowest coverage

and  assembled  more  than  50%  of  copies  at  all  ploidal  levels  above  7.0  Myr  and  10×.  NextPyper

obtained  the  highest  rate  of  successful  recovery  for  polyploids  at  any  tree-depth  when  coverage

reached 10×. Captus had a deceptively low copy recovery for ploidal levels above 6x, until the tree-

depth reached 15.0 Myr and coverage 50×. This was the tipping point for obtaining at least 50% of

copies across all ploidies. HybPhaser was only benchmarked at coverage 100× for the 10.0 Myr tree-

depth. Its performances perfectly mirrored the recovery rate of HybPiper.

http://mc.manuscriptcentral.com/systbiol

36

915

916

917

918

919

920

921

922

923

924

925

926

927

928

929

930

931

932

933

934

935

936

937

938

939

940

941

942

943

944

945

946

947

948

Systematic Biology

Page 38 of 79

High  tree-depths  (20.0,  30.0  Myr)  (Fig.  6  and  S8).—At  such  tree-depths  most  of  the  subgenomes

were well differentiated. At read coverage above 20×, all methods reported less than 15% of chimeric

sequences.  With  the  exception  of  HybPiper  that  systematically  failed  to  assemble  the  full-length

genes, all methods managed to recover most of the copies. Thus at the optimal conditions (30.0 Myr

and coverage 100×) for the dodecaploids, Captus, SORTER2 and NextPyper successfully assembled

88.1, 83.6 and 91.0% of the homoeologs respectively.

Very high tree-depths (40.0, 50.0 Myr) (Fig. S9-10).—These depths model paleopolyploids with fully

empirical data.

differentiated  subgenomes.  We  observed  sharp  performance  drops  in  Captus,  SORTER2  and

NextPyper compared to the previous depths. Captus seemed to struggle with the assembly of full-

length  genes  as  evidenced  by  the  inflation  of  the  fragmented  fail  category.  NextPyper  still

outperformed the other tools in terms of successful gene assembly (see heatmaps). We suggest that

the general recovery decrease in these three pipelines was due to their built-in filtering steps based

on probe/scaffold comparison designed to discriminate bona fide contigs. Despite using permissive

filtering settings, we posit the probe to sequence similarity was too low to retain the complete set of

reads or contigs that make up this noise free dataset.

For Peer Review Only

Splitted synthetic datasets

Regardless  of  tree  depth,  NextPyper  consistently  failed  to  retrieve  17-19  of  the  shortest

probes, out of which 6-7 and 3 were not retrieved by SPAdes and SAUTE respectively, 6 were filtered

out during homologs filtering step and, 3 were discarded by miniprot. We speculate that this coverage

based filter, overreacted to the uniform read depth from the simulation, which is unlikely to occur in

Compared  to  the  previous  simulation,  we  expected  the  benchmarked  pipelines  to  show  a

performance drop under these settings as the result of overall lower substitution rates since we were

excluding faster evolving introns. Because the pipelines lacked information enabling to link exons

from the same gene into a full length exonic gene model, successful assemblies should be assigned

to the fragmented success category.

We tested the Captus ability to stitch contigs with Scipio in order to obtain full-length CDS

for each gene. Captus produced unacceptable levels of chimeric scaffolds (over 50% for 6x and above)

across the parameter space, which were not improved with larger coverage (data not shown). In order

to  reconstruct  gene  models  in  fragmented  assemblies,  Scipio  sorts  overlapping  contigs  by  their

similarity score to the probe. Compatible fragments that do not overlap and have similar scores are

assembled  to  create  a  candidate  gene  (Keller  et  al.  2008).  Such  feature  is  incompatible  with  the

http://mc.manuscriptcentral.com/systbiol

37

Page 39 of 79

Systematic Biology

949

950

951

952

953

954

955

956

957

958

959

960

961

962

963

964

965

966

967

968

969

970

971

972

973

974

975

976

977

978

979

980

981

982

least one exon increases in the double-split data compared with the single-split. Missing one exon-

practice of target capture where probes are usually derived from outgroup taxa, which means that all

homoeologs are by definition at the same distance from the probe. Consequently, the similarity based

ordering  of  non-overlapping  contigs  becomes  non-informative,  which  results

in  random

concatenations of exons from different homoeologs. Likewise, contig stitching dramatically increased

the rate of chimeric sequence recovery for HybPiper, producing a majority of chimeras in polyploids

(between 40 and 60%, data not shown). Consequently, we analysed the new synthetic datasets without

activating the stitching functions of Captus and HybPiper.

Overall,  these  two  additional  simulations  showed  similar  trends.  The  most  pronounced

difference pertained to the higher standard deviation observed in the double-split dataset, mainly in

the fragmented fail and missing categories. This is a consequence of our scoring scheme: all exons

from a given gene share the same length and have evolved under the same substitution rate, along the

same tree, which translates into similar recovery probabilities. Thus, the probability of missing at

length  moves  a  gene  from  the  fragmented  success  to  the  fragmented  fail  category.  However,  the

probability  of  failure  depends  on  the  subgenome  tree  topology  and  thus  is  not  identical  for  all

For Peer Review Only

HybPiper  demonstrated  an  elevated  rate  of  chimeric  sequences  and  most  notably  managed  to

assemble  unique  genes,  which  looked  suspicious.  Furthermore,  it  was  surprising  to  observe  that

unique genes were obtained in polyploids, wherein HybPiper should have retrieved several ‘paralogs’

and therefore not attempted to stitch them together. We conjecture that contig recovery was too low

to disable stitching, which resulted in the fusion of unrelated exons that increased the chimeric rate.

Genes from the unique category were either bona fide sequences that were correctly assembled due

to  a  recovery  bias  for  some  gene  copies,  or  false  negative  instances  that  arose  from  the  lack  of

sequence  variation  between  the  homoeologous  exons  which  could  have  informed  the  chimera

Contrary to the continuous simulation, NextPyper was not the most effective tool at shallow

homoeologs. This accounted for the increased standard deviation in gene recovery.

and low tree-depth and was outmatched by Captus at 0.5 Myr and SORTER2 at 1.0 Myr, whereas it

proved to be the most effective at 1.5 Myr (Figs S11-13 for single-split, S23-25 for double-split).

However, because all success rates for Captus and SORTER2 declined with increasing read coverage

and that fragmented success contigs were partially transferred into fragmented fail, we suspect that

the  low  diversity  of  reads  artificially  boosted  the  overall  achievement  at  these  tree-depths  by

producing undetected chimeric sequences. We must underline that because of lower substitution rates

used in the single and double splits intron simulations, we cannot directly compare their tree-depths

against the continuous simulation.

http://mc.manuscriptcentral.com/systbiol

38

detection.

Systematic Biology

Page 40 of 79

At intermediate tree-depths (3.0, 5.0, 7.0, 10.0, 15.0 Myr, Figs S14-18 for single-split, S26-

30 for double-split) NextPyper outperformed the competition at 20× coverage and above, reaching a

staggering 90% recovery for dodecaploids (100×, 10.0 Myr) in both single and double-split datasets.

SORTER2 was second best with 60% and 50% success rates, whereas Captus only managed 10%

and less than 5% in single and double-split data respectively.

As observed previously, for high tree-depths (20.0, 30.0 Myr, Figs S19-20 for single-split, S31-32

for double-split) most polyploid copies were perfectly recovered given sufficient read coverage (30×

and above) by NextPyper and SORTER2. Also noteworthy was the drop in performance for Captus

999 miniprot2 filtering; for a given gene copy, whenever a single exon was reported as too dissimilar to

with additional splits: Fewer genes were assembled in polyploids and with higher variance. Moreover,

Captus’s  difficulty  in  assembling  octaploid  sequences  was  surprising  since  at  large  tree-depths

homoeologs were sufficiently distinct to be perfectly recovered by NextPyper and SORTER2.

At very high tree-depths (40.0, 50.0 Myr, Figs S21-22 for single-split, S33-34 for double-

split),  we  observed  the  significant  drop  in  performance  previously  reported  for  the  continuous

datasets.  NextPyper  reached  a  plateau  at  ~40%  and  ~35%  of  fragmented  success  genes  across  all

ploidies at deeper coverage (30× and higher) single and double-split data respectively. Most of the

genes  were  transferred  to  the  fragmented  fail  category.  We  interpret  this  trend  as  the  effect  of

For Peer Review Only

Although the recovery rate of Captus was close to NextPyper’s in the single-split simulation,

it plummeted below 1% across all ploidies in double-split data, without noticeable rise in chimeric

sequences or fragmented fail genes. Consequently, most sequences were filtered away during Scipio

processing,  although  the  mean  identity  between  probe  and  simulated  sequences  was  still  slightly

above the 60% threshold used during the Captus runs to retain a contig. We observed that though

discarded so many contigs that not a single gene was covered at more than 70%, which explains why

its probe sequence, the whole gene was deemed too fragmented.

the fragmented success category was empty.

1006 MEGAHIT  managed  to  correctly  assemble  all  exons  in  homoeologs,  the  Scipio  similarity  filter,

983

984

985

986

987

988

989

990

991

992

993

994

995

996

997

998

1000

1001

1002

1003

1004

1005

1007

1008

1009

http://mc.manuscriptcentral.com/systbiol

39

Page 41 of 79

Systematic Biology

For Peer Review Only

FIGURE 11. Scatter plot showing the effect of homoeologs similarity on the recovery rate for four

benchmarked pipelines at maximum coverage (100×). Recovery is computed as the ratio of the loci

included in successful categories (unique, duplicated, fragmented success) over the total number of

loci. Ploidies are visualized with different symbols. In order to mitigate overlap, the data points are

slightly  offset  below  and  above  the  horizontal  lines  representing  divergence  time.  Similarity  was

computed from the p-distance.

Alt  text:  Scatter  plot  showing  the  effect  of  homoeologs  similarity  on  the  recovery  rate  for  four

benchmarked pipelines at maximum coverage (100×).

Subgenome divergence drives sequence recovery

The effect of homoeolog similarity on the recovery rate was visualised on a scatter plot (Fig.

11)  that  for  each  polyploid  represents  the  recovery  rate  (sum  of  the  successful  categories  as  a

percentage of the total number of simulated homoeologs in the individual) in ideal condition (100×

coverage) at every tree-depth. The plot demonstrates a clear correlation between higher recovery and

increased  homoeolog  differentiation  in  all  pipelines.  Recovery  rate  in  HybPyper  increased  when

homoeolog  similarity  dropped  below  95%.  Still,  the  number  of  recovered  copies  was  remarkably

constant and low, across ploidies at a given tree-depth. At similarity above 99%, Captus, HybPiper

and SORTER2 recovered a majority of copies only in tetraploids. More than 50% of hexaploids were

http://mc.manuscriptcentral.com/systbiol

40

1010

1011

1012

1013

1014

1015

1016

1017

1018

1019

1020

1021

1022

1023

1024

1025

1026

1027

1028

1029

1030

1031

1032

1033

1034

1035

1036

1037

1038

1039

1040

1041

1042

1043

1044

1045

1046

1047

1048

1049

1050

1051

1052

Systematic Biology

Page 42 of 79

obtained at <90% similarity by Captus and at <92% by SORTER2, whereas such levels were achieved

already  at  <98%  by  NextPyper.  Higher-level  ploidies  followed  a  similar  trend:  Octaploids  and

decaploids and the unique dodecaploid individual, taken together, were resolved in majority at <85%,

<90%, <95% similarity by Captus, SORTER2 and NextPyper respectively. This plot illustrates that

at high coverage, the main driver of homoeolog separation was not ploidy but the amount of sequence

divergence between copies.

We  computed  the  Pearson’s  r  between  gene  length  and  NextPyper  recovery  rate  for  the

dodecaploid accession across all simulated read coverages and tree depths (Table S9). Two opposite

trends  were  at  play:  The  first  trend  was  linked  with  read  coverage.  At  lower  read  coverage,  we

observed  a  negative  correlation,  which  is  expected  as  we  had  already  observed  higher  assembly

fragmentation when few reads were included. The second trend was related to tree depth. Indeed,

below 7 Myr, shorter loci were better assembled than longer ones. This might be a genuine behavior

or a methodological bias, due to our propensity to better detect misassemblies in longer sequences,

especially when few SNPs are present as it is the case at shallow depths. Given sufficient coverage

(>30×), the tendency started to revert at 7 Myr, and in deeper trees we obtained high correlations

between locus length and recovery rates.

For Peer Review Only

FIGURE  12.  ASTRAL-Pro  3  subgenome  tree  for  the  Azorella  phylogenomic  analysis  based  on  the

A353 universal set. The left-hand side represents the tree with branch lengths in substitution-per-site

units and indicates the Astral posterior probability above the branches. The right-hand side focuses

on  the  tree’s  topology.  The  number  of  gene  trees  concordant/conflicting  with  a  given  node  are

http://mc.manuscriptcentral.com/systbiol

41

Page 43 of 79

Systematic Biology

1053

1054

1055

1056

1057

1058

1059

1060

1061

1062

1063

1064

1065

1066

1067

1069

1070

1071

1072

1073

1074

1075

1076

1077

1078

1079

1080

1081

1082

1083

1068 motifs stem, among other factors, from heterozygous variants whose reads were co-assembled into

components. These reads can originate from allele variants, sequencing errors or off-target reads that

were  captured  due  to  high  similarity  to  the  probe.  These  convolutions  create  tribbles  that  hamper

homoeolog  separation  during  the  assembly.  Finally,  because  of  the  sheer  number  of  sequenced

individuals (127), the Azorella dataset could allow us to investigate the effect of SATs from multiple

closely related samples on homoeolog recovery.

depicted next to it. Pie charts display the output of PhyParts, in terms of percentage of concordant

gene  trees,  percentage  in  the  top  alternative  bipartition,  other  conflicting  topologies,  and

uninformative genes.

Alt  text:  ASTRAL-Pro  3  subgenome  tree  for  the  Azorella  phylogenomic  analysis  annotated  with

ASTRAL branch support and subgenome tree/gene trees conflict.

Simulations demonstrated a clear advantage for NextPyper compared to alternative pipelines

Empirical datasets

for recovering homoeologs in higher-level polyploids, i.e., above tetraploidy, given sufficient read

coverage. Yet, we ought to test whether this efficacy was transposable to empirical data. The Azorella

dataset offered several key advantages: In addition to including many hexaploids and one decaploid

species,  its  tree-length  (c.  16.65  Myr;  Ning  et  al.  2026)  falls  into  the  range,  wherein  NextPyper

performed the best in the context of synthetic data. A further appeal of this dataset was its read set

complexity. We had noticed that we failed to replicate in our simulations the entangled De Bruijn

graphs  full  of  bubbles  and  superbubbles  commonly  observed  in  empirical  assembly  graphs.  Such

For Peer Review Only

TABLE 1. NextPyper sequence recovery with different seed selection strategies performed on the

Azorella empirical dataset. See Ning et al. 2026 for a description of the samples. The no-interseeds

strategy  only  uses  the  native  sequences  generated  by  MetaSPAdes  during  SAUTE  assembly.  The

sister-interseeds approach augments the native set with complementary seeds from the most similar

accessions,  whereas  in  all-interseeds  mode,  NextPyper  collects  complementary  seeds  across  the

whole  dataset.  For  each  sample/strategy  combination,  we  report  the  total  number  of  sequences

produced by the pipeline, their N50, the number of recovered loci, the number of loci affected by

tribbles and the total number of tribbles.

no-interseeds

sister-interseeds

all-interseeds

sample

# seqs N50

# loci

loci

tribbles # seqs N50

# loci

loci

tribbles

# seqs N50

loci

loci

tribbles

# tribble

# total

# tribble

# total

#

# tribble

# total

Azburkartii_NY

BG2434 (2x)

817

1064

319

1

2

895

1050

327

2

3

885

1052 325

2

3

http://mc.manuscriptcentral.com/systbiol

42

Systematic Biology

Page 44 of 79

Azlycopodioides

_NYBG2433

(2x)

635

1305

288

Azranunculus_N

YBG2447 (2x)

452

506

253

Azallanii_HikA1

(4x)

1204 1052

336

Azcyanopetala_

Bro1 (4x)

1235

999

336

Azexigua_Dun1

(4x)

994

1215

306

0

0

0

1

1

0

0

0

1

1

637

1305

288

446

524

247

1313 1089

337

1349 1047

342

1091 1267

314

0

0

3

1

2

0

0

3

1

3

716

1284 294

466

517

251

1321

1092 338

1360

1047 342

1119

1267 315

1161 1084

1066 1158

1760 1054

1244 1074

1597 1049

1065 1234

1225 1172

328

1414 312

1125 338

1131 337

1189 333

0

0

0

4

1

1

1

0

0

1

1

0

0

0

0

5

4

3

3

0

309

863

294

330

328

337

334

722

327

728

320

307

338

332

879

1415

1161

1286

1082

1057

1138 1190

1275 1132

1813 1127

For Peer Review Only

1391 1088

1739 1086

1236 1260

1394 1179

1798

1325

1341

1407

1750

1270

1405

1119

1153

812

317

815

330

340

330

335

318

326

323

333

308

768

313

768

0

0

2

4

0

0

0

0

1

1

2

2

2

2

4

4

1

1

0

0

0

0

1

1

1

1995 1183

327

13

1

8

1083 342

1086 335

1251 327

1176 332

2013

1179 329

318

320

1966 1093

327

Azfragosea_CA

NB797854 (4x)

974

697

Gia (4x)

783

1415

51327A (6x)

1153

764

Azhydrocotyloid

es_Dob6 (4x)

Azroughii_CHR

617267 (4x)

Azschizeilema_

Azcockaynei_M

an1 (6x)

Azhookeri_AK3

Azlyallii_CHR5

42359 (6x)

Aznitens_Wai4

(6x)

Azpallida_Bro4

(6x)

Azpolaris_End2

(6x)

Azrobusta_CHR

Azcolensoi_Mau

B1 (10x)

Azcolensoi_Mau

617278 (6x)

1030

728

0

0

3

1

2

0

0

1

0

5

2

0

1

3

0

1

8

B10 (10x)

1858 1108

321

Hydrocotyle_out

group (2x)

1731

912

318

6

2

6

2

1788 1228

328

11

17

1826

1218 328

10

1792

906

316

1

1

1766

912

316

1

0

0

3

1

4

0

0

4

0

7

4

0

1

3

0

1

12

18

1

1084

1085

1086

1087

1088

Effect of additional seeds.—Interestingly, sister-interseeds and all-interseeds modes produced very

similar assemblies in terms of overall statistics, including metrics related to tribbles (Table 1). With

additional seeds, assemblies tended to improve in hexa- and decaploids when number and length of

sequences and the number of loci were considered, albeit the number of tribbles moved slightly up.

http://mc.manuscriptcentral.com/systbiol

43

Page 45 of 79

Systematic Biology

1089

1090

1091

1092

1093

1094

1095

1096

1097

1098

1099

1100

1101

1102

1103

1104

1105

1106

1107

1108

1109

1110

1111

1112

1113

1114

1115

1116

1117

1118

1119

1120

1121

Yet,  extra  seeds  had  a  slight  detrimental  effect  on  lower  ploidies.  We  interpret  that  the  effect  of

dramatically adding more seeds was negligible in this small dataset, because the sequence space that

would inform the SAUTE assembly was already mostly covered using sister seeds, and little gain was

accomplished with additional sequences. A closer look at the two seed sets revealed that the number

of SATs was very similar and the main difference was the inclusion of outgroup sequences in the

SATs of ingroup taxa. It is likely that because of their larger genetic distance, the outgroup sequence

had insignificant effects on the ingroup assemblies.

Assembly metrics showed the largest increase when individual seeds were supplemented by

or paralogs could raise the N50.

seeds from additional individuals, i.e., the transition from no-interseeds to sister-interseeds boosted

the overall number of recovered loci, N50 and the total number of assembled sequences, at the cost

of  creating  additional  tribbles.  The  largest  improvement  was  obtained  for  the  tetraploid  accession

A_schizeilema_Gia,  for  which  15  additional  loci  were  recovered  and  80  extra  sequences  were

assembled. The highest N50 gain was attained for the decaploid Azcolensoi_MauB10, with a 120 nt

difference between the two assemblies. Granted, there are a couple of caveats to take into account

when  considering  the  increase  in  number  of  sequences  and  N50  values  as  improvements.  Indeed,

fragmented assemblies would multiply the number of scaffolds, whereas co-assembly of homoeologs

For Peer Review Only

interseeds and all-interseeds), compared to assemblies that relied only on individual seed sets. We

report  our  results  of  the  effect  of  reassembly  in  Table  S10.  First,  we  explored  how  SAUTE  seed

coverage threshold impacted the assembly, by carrying a single stage assembly with 20% coverage

Trouble  with  tribbles.—Tribbles  were  observed  at  every  ploidal  level,  although  the  number  of

affected loci was the highest in one of the decaploids. Both number of loci producing tribbles and

coverage adversely affected the number of recovered loci. Loci sequenced at low read-depth, that

would typically be assembled in fragmented shorter scaffolds were missing as demonstrated by the

(t=0.2) and the default 50% coverage (t=0.5) selected for the reassembly. Increasing the required SAT

total  number  of  tribbles  increased  when  SATs  were  assembled  from  several  accessions  (sister-

lower  number  of  recovered  sequences  and  higher  N50  values.  Yet,  the  number  of  tribbles  was

dramatically reduced, indicating that increasing SAT coverage threshold was an effective strategy for

resolving complex assembly graphs. Furthermore, we tested the effect of varying k-mer size in the

reassembly, by running NextPyper with the larger SAT coverage threshold for the primary assembly

(t=0.5) and secondary assembly (t´=0.5) and applied the k-mer length used for the assembly to the

reassembly. We observed that compared to the default settings (t=0.2, t´=0.5, k=0.7), that reduce k-

1122 mer  length  in  the  reassembly  to  70%  of  the  primary  k-mer,  alternative  parameters  (t=0.5,  t´=0.5,

1123

k=1.0)  recovered  significantly  fewer  loci,  missing  as  many  as  28  (e.g.  the  hexaploid

http://mc.manuscriptcentral.com/systbiol

44

Systematic Biology

Page 46 of 79

Azrobusta_CHR617278).  The  most  severe  effect  was  observed  at  the  tribble  count:  Although  the

alternative analysis contained before reassembly less than half the number of tribbles of the default

approach, it still harboured substantially more problematic components in its final set. This effect was

the most significant in the highest-level polyploids, i.e., the decaploid Azcolensoi_MauB1 had still

75 tribbles left compared to 14 when using default parameters.

Effect  of  additional  individuals  and  ploidy  capping.—Using  the  sister-interseeds  approach,  we

compared the effect of additional individuals of the same species on the recovery rate. Table S11

further investigation.

displays assembly metrics and tribble counts when the whole complement of 127 individuals for the

19  species  was  analyzed  simultaneously.  Surprisingly,  changes  appeared  to  be  stochastic  with

additional individuals being beneficial for some species and detrimental for others. Overall, the effect

was marginal. Whether this result can be generalized to datasets with more divergent species requires

NextPyper  offers  the  option  to  restrict  the  number  of  variants  generated  from  single

components by SAUTE according to samples’ ploidal levels. We analyzed the whole dataset with

this  option  and  reported  the  results  in  Table  S12.  Capping  decreased  recovery,  produced  fewer

sequences and recovered fewer loci. N50 was slightly higher when ploidy was used, hinting that fewer

of the short sequences were present in the final sequence set. The number of tribble affected loci and

total amount of tribbles were very similar. We conjecture that because capping with ploidy level 2n

selects for each component the first n variants with the highest k-mer coverage, it might preferentially

retain  allelic  variants  for  homoeologs  with  higher  affinity  to  the  baits,  discarding  in  the  process

For Peer Review Only

Azorella  subgenome  tree.—As  a  proof  of  concept,  we  processed  the  exonic  alignments

generated by NextPyper (with default settings) for the small Azorella dataset with standard alignment

sanitizing tools and built a subgenome tree. In these bifurcated multilabeled trees, allopolyploids are

represented by multiple subgenomes that cluster with their respective potential progenitors (Fig. 12).

Local posterior probabilities reported by ASTRAL-Pro, displayed large variation across the tree with

genuine homoeologs with lower coverage.

1124

1125

1126

1127

1128

1129

1130

1131

1132

1133

1134

1135

1136

1137

1138

1139

1140

1141

1142

1143

1144

1145

1146

1147

1148

1149

1150

1151 many internal branches endowed with negligible support. Bipartition analysis using phyparts revealed

1152

1153

1154

1155

1156

1157

1158

large incongruence among genes supporting relationships of diploids and allopolyploid subgenomes.

Interestingly, the dataset contained very little phylogenetic signal for informing many branches, even

terminal ones that are typically better inferred, as demonstrated by the large proportion of genes that

conflict or support a split with less than 50% bootstrap support (grey areas of pie charts). Moreover,

the number of concordant and conflicting genes varied greatly across the subgenome tree, with many

nodes characterised by a majority of genes supporting alternative relationships to the ASTRAL-Pro

topology.  The  low  amount  of  phylogenetic  signal  could  be  attributed  to  the  exonic  nature  of  the

http://mc.manuscriptcentral.com/systbiol

45

Page 47 of 79

Systematic Biology

1159

1160

1161

1162

1163

1164

1165

1166

1167

1168

1169

1170

1171

1172

1173

1174

1175

1176

1177

1178

1179

1180

1181

1182

1183

1184

1185

1186

1187

1188

aligned sequences, highly conserved due to functional constraints. Using ‘supercontig’ data would

certainly improve the tree in terms of support and resolution, but at the cost of additional sequence

postprocessing: Exon flanking regions tend to assemble off-target reads that need to be filtered away,

while  preserving  bona  fide  ‘splash’  data.  We  interpret  the  large  amount  of  discordance  as  mainly

resulting  from  misidentified  homoeologs:  Before  subgenome  phasing  we  had  to  downsize  the

alignments in order to only retain the number of copies for each taxon compatible with its ploidy.

Yet, we did not attempt to pinpoint the origin of supernumerary sequences, which could have been

allelic  variants  or  paralogs,  and  instead  randomly  reduced  the  sequence  set.  Consequently,

homologizer could have associated genuine homoeologs with spurious sequences during subgenome

phasing. This issue of gene mis-assignment could be mitigated by improving sequence filtering prior

to phasing, i.e., by using read coverage for distinguishing alleles and applying more stringent length

filters to remove paralogs. Moreover, phylogenetic noise coming from uncertain phasing could be

reduced by applying a higher maximum a posteriori threshold for filtering spurious assignment. In

addition  to  these  technical  challenges,  the  subgenome  relationship  could  have  been  obscured  by

conflicting signals from ILS as expected in insular species radiation, and the introgression signal that

was inferred in this dataset (Ning et al. 2026). It should be noted that homologizer does not take ILS

For Peer Review Only

using  target-capture  data  (i.e.,  ASTRAL  species  tree,  SNaQ  network;  Solís-Lemus  et  al.  2017,

SplitsTree network; Huson and Bryant 2006, cloudogram of SNAPP Trees; Bryant et al. 2012), all

based on HybPiper’s supercontigs. Allopolyploid parentage was best suggested by the cloudogram

produced  from  biallelic  SNPs  extracted  from  Hyb-Seq  data,  despite  that  it  represented  a  mix  of

paralogous  and  homoeologous  discordant  signals.  In  contrast,  NextPyper  data  achieved  an

unprecedented  resolution  in  this  clade,  unveiling  the  majority  of  polyploidization  events.  Yet,  we

not represent a definitive reconstruction of the polyploid species relationships. Indeed, further work

is required to identify potential bias, unveil the causes of gene trees/species tree discordance, integrate

genome size data and refine subgenome assignment by including additional accessions. With those

disclaimers aside, the subgenome tree revealed the allopolyploid origin of all included polyploids

(Fig. 12). The hexaploids A. polaris, A. lyallii and A. robusta were associated within three distinct

highlight that this phylogeny is meant to serve as an illustration of the pipeline performance, and does

The original publication of the Azorella dataset included a large array of phylogenetic analysis

into account during homoeolog phasing (Freyman et al. 2023).

1189 monophyletic groups, and remarkably within each group with the same branching order. This pattern

1190

1191

1192

1193

indicates  that  the  three  taxa  originated  from  a  shared  polyploidization  event,  with  subsequent

divergence. Given the comb-like structure in this part of the tree, the most likely scenario consists of

two successive hybridisations involving unsampled diploid lineages. For ease of discussion, we have

assigned the remaining polyploids to three monophyletic groups (α, β, γ) that have played a key role

http://mc.manuscriptcentral.com/systbiol

46

1194

1195

1196

1197

1198

1199

1200

1201

1202

1203

1204

1205

1206

1207

1208

1209

1210

1211

1212

1213

1214

1215

1216

1217

1218

1219

1220

1221

1222

1223

1224

1225

1226

1227

1228

Systematic Biology

Page 48 of 79

in progenitors’ contributions. All tetraploids appeared as independent polyploidizations involving a

subgenome  of  each  of  the  β  and  γ  groups.  A.  cockaynei  and  A.  nitens  stem  from  a  shared

hexapolyploidization  involving  the  lineages  α,  β  and  γ.  They  were  closely  associated  with  the  A.

allanii and A. roughii subgenomes in the α and β groups, which indicated that their tetraploid ancestor

was involved in the hexapolyploidization. The hexaploid A. palida contained two subgenomes of β

and one from γ, and the hexaploid A. hookeri possessed two subgenomes from α and one from β. Our

tree confirmed the close relationship between the decaploid A. colensoi and A. hookeri, two species

sharing nearly identical plastomes (see Ning et al. 2026), and between A. allanii and and A. roughii

in  the  β  and  γ  groups.  There  was  little  consistency  in  the  phylogenetic  relationships  of  the  two

individuals  of  the  decaploid  A.  colensoi.  While  we  could  envision  a  polytopic  origin,  we  favor

alternative explanations: We have carried the analysis under the assumption that A. colensoi evolved

through successive allopolyploidization and therefore we should seek to recover five homoeologous

copies. It is however conceivable that autopolyploidization was involved, which could have increased

similarity between subgenomes. Depending on sequence divergence, some loci would have kept their

full complement of copies, whereas the allele collapsing step of NextPyper would have filtered others

out. This copy unbalanced between loci would have biased the subgenome phasing. For instance,

given the low support values, subgenomes C and D from MauB1 appear based on allelic variants or

ohnologous copies rather than homologous copies. Based on support values, we conjecture that we

either did not assemble or did not retain the MauB1 homoeolog associated with the subgenomes A.

colensoi MauB10|A and A. hookeri |B. Similarly, we are missing the MauB10 homoeolog associated

For Peer Review Only

Benchmarking NextPyper

DISCUSSION

topology on homoeolog recovery. In neopolyploids, simulations have demonstrated that NextPyper’s

Our simulation revealed the interplay between read coverage, subgenome divergence and tree

with A. allanii |A, A. roughi |A and A. colensoi MauB1|A.

recovery rate was best or second-best to SORTER2, which implements an allele phasing step that

enhances  homoeolog  recovery.  However,  in  empirical  data  any  pipeline  would  fail  to  tease  apart

alleles from homoeologs at low tree depths, which would severely hamper successful recovery. Yet,

we  posit  that  NextPyper’s  performances  could  be  boosted  by  performing  allele  phasing  in

neopolyploids à la SORTER2 (or by turning off the collapse alleles step). Here, a simple mapping

and diploid phasing algorithm (e.g., SAMtools phase) would suffice to obtain some of the missing

sequences. Such an additional step could produce data amenable to population level studies or to the

exploration of hybridization between deep divergent lineages (~20 Mya or more; Tseng et al. 2024).

The low performance of HybPiper in diploids is unexpected at the lowest read depth (Fig. 3, 7) which

http://mc.manuscriptcentral.com/systbiol

47

Page 49 of 79

Systematic Biology

1229

1230

1231

1232

1233

1234

1235

1236

1237

1238

1239

1240

1241

1242

1243

1244

1245

1246

1247

1248

1249

1250

1251

1252

1253

1254

tools due to low similarity between target sequences and probes.

fluctuates between 2.7 and 4.7%, whereas this rate is significantly higher in the a priori more difficult

setting  of  tetraploids  where  it  recovered  up  to  15.7  %  of  the  sequences  at  0.5  Myr.  Since  we  are

simulating read depth per homoeolog, we conjecture that additional reads from the tetraploid copies

act as extra coverage for some of those homozygous loci. Thus, whereas HybPiper recovers some

homoeologs in polyploids, read depth is too shallow for assembling diploids.

For  mesopolyploids,  NextPyper  clearly  outperformed  alternative  target  capture  analysis

pipelines,  especially  for  higher-level  allopolyploids  above  20×.  Interestingly

in  younger

paleopolyploids (20-30 Myr), all tested pipelines had excellent recovery rates, given sufficient read

coverage, usually above 70% , even for the highest-level polyploids (although sequences assembled

Remarkably,  as  demonstrated  in  Figure  11,  NextPyper  embraced  the  largest  breadth  of

by HybPiper were highly fragmented). For older paleopolyploids, the recovery rate failed in all tested

homoeolog  divergence  when  recovering  sequences  at  high  coverage.  We  observed  that  some  loci

were more inclined to generate tribbles, when they contained repetitive regions or were similar to

other co-captured loci, and unsurprisingly that ploidy was positively correlated with the amount of

identified  tribbles.  We  found  that  isolating  tribble-prone  loci  and  reassembling  them  with  more

stringent  parameters  mitigates  their  impact.  Surprisingly,  contrary  to  the  expectation  that  longer

(more  specific)  k-mers  would  contribute  to  tribble  resolution,  we  found  that  using  shorter  k-mers

during re-assembly reduced the assembly graph complexity. Tribbles are a major source of chimeric

sequences as they tend to be resolved into numerous artificial combinations of sequence regions from

For Peer Review Only

use ploidal levels for capping the number of variants derived from tribbles, although such filtering

did not improve the global recovery rate in empirical data. Furthermore synthetic data revealed the

high propensity of all tested pipelines to assemble chimeric sequences out of homoeologous reads at

shallow tree depth and/or low read coverage. NextPyper appeared as the most susceptible to chimeric

NextPyper does not rely on ploidy knowledge of the sample to retrieve homoeologs. It can

different loci.

1255 misassembly in the 0.5-5.0 Myr range. However, this observation is partly misleading about the true

1256

1257

1258

1259

1260

1261

1262

performances of the pipeline, because NextPyper actually managed to recover a substantial number

of  homoeologs  in  higher-level  polyploids,  whereas  other  tools  failed  to  assemble  most  of  the

sequences.  Producing  noticeably  more  sequences  implied  that  a  larger  number  of  chimeras  were

discovered. It remains to be tested how the chimeras produced by the SAT extension step influence

SAUTE’s assembly. If SAUTE were to generate additional chimeras due to the presence of chimeric

seeds, we suggest that an additional chimera filtering step could be implemented after the merging of

intra and inter-SATs (Fig. 1) and before running SAUTE.

http://mc.manuscriptcentral.com/systbiol

48

1263

1264

1265

1266

1267

1268

1269

1270

1271

1272

1273

1274

1275

1276

1277

1278

1279

1280

1281

1282

1283

1284

1285

1286

1287

1289

1290

1291

1292

1293

1294

1295

1296

1297

Systematic Biology

Page 50 of 79

We predict the chimera problem to be even more acute in empirical polyploid data, where de

novo assembly tools actually target the paranome (see Almeida-Silva and Van de Peer 2025), that is,

the whole collection of homoeologs, ohnologs and paralogs. These supplementary sequences offer

additional misassembly possibilities that would only be correctly resolved at higher read coverage.

Consequently, we urge caution regarding the usage of exon stitching methods in presence of paralogs

and homoeologs, even at low ploidal levels.

How  efficient  will  NextPyper  be  in  autopolyploids?  Our  simulation  included  a  single

autopolyploid accession (4x), which was among the best recovered tetraploids. We suspect that in the

with an allele phasing step in neoautopolyploids.

simulation template tree, the two ohnologs were well separated and behaved instead as homoeologs.

In  general,  we  posit  that  successful  recovery  of  ohnologs  will  be  lower  than  for  homoeologs.

However, given sufficient read coverage, longer exons could be isolated. In order to boost recovery

rate of ohnologs and better remove chimeric scaffolds, the regular pipeline could be supplemented

Synthetic data limitations

For Peer Review Only

Because  all  loci  were  simulated  at  a  constant  substitution  rate  for  given  tree  depth,  they

contained a constant amount of sorting signal for homoeolog assembly, when normalised by length.

This  does  not  reflect  empirical  data  with  diverse  substitution  rates  across  targeted  genes.  During

enrichment, genes which tend to accumulate more changes compared to the probe are preferentially

omitted/lost (Bartoš et al. 2023). The same phenomenon is likely at play in homoeologous sets, where

different recovery rates are expected depending on the post‐polyploidization fate of the duplicated

genes.  Homoeologs  can  be

lost  during  diploidization.  Retained  genes  can  experience

subfunctionalization  or  neofunctionalization  which  might  modify  their  selection  regime  and

Furthermore, we did not evaluate intron enrichment as it would occur in empirical data. We

similarity to the probe, affecting in turn their affinity to the baits during hybridization.

or long regions not bridged by pair information that would connect the exons. In the former case, read

coverage was uniform between introns and exons, while in the latter we did not model the splash

region.  Advanced  simulators  are  available  for  target  capture  data  in  order  to  model  DNA

fragmentation,  the  dynamics  of  probe  hybridization  and  exon-intron  differential  coverage  (e.g.,

CapSim; Cao et al. 2018). We relied on genomic read data simulators instead, because we aimed to

isolate the factors that mostly affect exon recovery. Simulating more accurately the wet lab capture

phase,  would  have  added  an  extra  layer  of  complexity  that  would  have  obscured  the  effect  of

homoeolog similarity, probe distance and chimera formation.

http://mc.manuscriptcentral.com/systbiol

49

1288 modelled intron either as short regions with faster evolutionary rates that would be fully recovered,

Page 51 of 79

Systematic Biology

1298

1299

1300

1301

1302

1303

1304

1305

1306

1307

1308

1309

1310

1311

1312

1313

1314

1315

1316

1317

1318

1319

1320

1321

1322

1323

1324

1325

1326

1327

1328

1329

1330

1331

1332

statistics are generated for each stage in order to guide the fine tuning.

In target capture approaches, the efficiency of the method depends on the quantity and the

quality of the DNA, which rests on the age of the sample and its degree of preservation (Nunes et al.

NextPyper parameters

In order to tweak the analysis to a specific dataset, most of NextPyper default parameters can

be overridden, chief among them is the k-mer size for the de novo assembly. The choice of k-mer

represents a trade-off: A small value is instrumental for finding read overlaps, which is helpful in

regions with low sequencing coverage, but makes it harder to resolve repeats and low-complexity

regions, as shorter k-mers are more likely to be identical by chance, resulting in a more tangled graph.

Conversely,  a  large  value  provides  greater  specificity  and  can  span  across  shorter  repetitive

sequences, helping to resolve them. However, larger values also require higher sequencing coverage

to ensure that all true k-mers are present in the data. Insufficient coverage could produce a fragmented

De Bruijn graph with many disconnected components and a lower completeness assembly (Chikhi

and Medvedev 2014). Unlike multi-k-mer assemblers (e.g. SPAdes, MEGAHIT) that include a large

range of k-mers for the assembly, SAUTE only uses two sizes that are determined automatically. Yet

the  user  has  full  agency  to  modify  the  SAUTE  assembly  and  reassembly  parameters.  Detailed

Probe to target divergence

For Peer Review Only

2022). Yet, the genetic distance between baits and the target DNA is just as crucial. Empirical tests

have shown that the capture success, measured as the sequencing depth of coverage (Bragg et al.

2016), the sensitivity (the extent to which probes are covered by reads), the specificity (the extent to

which reads map to probes, see Portik et al. 2016) and the number of recovered loci (Bartoš et al.

2023), decreases as a function of sample and probe genetic distance. Although the distance threshold

above  which  the  capture  success  significantly  declines  is  group  specific  and  not  always  clearly

identified, Bragg et al. (2016) proposed that 10% is a reasonable estimation, while others indicated

distances up to 15% (Mayer et al. 2016) or as low as 5% (Kamaraj et al. 2019). Capture efficiency

could decrease gradually with genetic distances without a clear break at a given value (Lemarcis et

al.  2025).  Yet,  Liu  et  al.  (2019)  have  shown  that  capture  success  drops  significantly  when  probe

sequences  used  in  a  targeted  sequencing  kit  diverge  >30%  from  their  intended  targets.  Here,  the

reported genetic distances are actually based on the median from probe sets that usually incorporate

rapidly  evolving  loci  that  contain  phylogenetic  signals  at  shallow  scales  of  divergence,  and  more

slowly  evolving  loci,  more  likely  to  hybridize  successfully  with  probes  at  greater  phylogenetic

distances. Furthermore, modified hybridization protocols have been devised for extending the power

of the capture method to highly divergent targets, up to an astounding 39% sequence divergence (Li

et  al.  2013).  Because  such  a  large  scope  of  genetic  variation  could  theoretically  allow  for  hybrid

http://mc.manuscriptcentral.com/systbiol

50

Systematic Biology

Page 52 of 79

capture  of  targeted  loci,  we  have  expanded  our  simulation  settings  to  include  sequence  similarity

between  probe  and  target  as  low  as  55-60%  in  the  40  and  50  Myr  old  trees.  However,  in  our

simulation, recovery rates reached a plateau at 40 Myr due to genetic saturation.

In addition to its effect on the actual DNA capture, high probe to target divergence brings

challenges to the bioinformatics analysis. Since HybPiper maps reads to the probes before assembly

in order to decontaminate the data from off-target sequences, many bona fide reads are excluded in

fast evolving regions. This effect was amplified in deeper trees, resulting in increasingly fragmented

assemblies. All tested pipelines include an assessment of the similarity of the scaffolds to the probe

set,  either  as  a  sanitizing  step  (SORTER2)  or  as  a  means  to  identify  intron-exon  boundaries

(HybPiper, Captus, NextPyper). We have observed that this step is the major hindrance to successful

recoveries in the deepest trees. There is an additional tension in empirical data between lowering the

similarity threshold in order to retrieve potential low similarity targets and symmetrically increasing

the retained off target scaffolds. NextPyper approaches the problem by setting a low threshold during

filtering  and  thus  reporting  many  off-target  paranome  sequences  that  can  be  identified  during

phylogenetic postprocessing, rather than missing homoeologs.

Along with higher homoeolog divergence, increased read coverage and lower genetic distance

between baits and targets, locus recovery in polyploids is positively impacted by the length of the

probes. Consequently, target capture in higher polyploids would benefit from custom probe sets that

consider length in addition to the usual criteria (e.g., copy number, phylogenetically informativeness)

For Peer Review Only

Lessons from empirical data

Simulated data hardly matched empirical sequences when it comes to model the diversity of

reads  that  originate  from  off-target  capture  and  sequencing  errors.  Although  few  tribbles  were

detected during the simulation, they were abundant in the Azorella dataset. Empirical data enabled

the exploration of several parameters that influence recovery. They exposed a tension between the

number of recovered loci, when additional seeds from sister species were guiding the assembly and

the potential proliferation of chimeric scaffolds. Applying all possible seeds to the assembly did not

during probe design.

1333

1334

1335

1336

1337

1338

1339

1340

1341

1342

1343

1344

1345

1346

1347

1348

1349

1350

1351

1352

1353

1354

1355

1356

1357

1358

1359

1360

1361 move the needle in our settings compared to a strategy when only the seeds from the most closely

1362

1363

1364

1365

1366

1367

related  species  were  used.  Yet,  this  could  change  in  more  complicated  scenarios  including  larger

phylogenetic breadth and admixture between the polyploids.

Applying our pipeline to the Azorella data brought to the limelight the challenges of building

a subgenome tree when switching from a data drought to a flood of sequences. In this context, prior

to  subgenome  phasing,  the  identification  and  removal  of  scaffolds  representing  paralogs,  allelic

variants and mis-assemblies is critical. Because assembly errors are mainly located in the flanking

http://mc.manuscriptcentral.com/systbiol

51

Page 53 of 79

Systematic Biology

1368

1369

1370

1371

1372

1373

1374

1375

1376

1377

1378

1379

1380

1381

1382

1383

1384

1385

1386

1387

1388

1389

1390

1391

1392

1393

1394

1395

1396

1397

1398

1399

1400

1401

1402

regions, we recommend performing most of the filtering on exonic sequences. Then from the reduced

exonic  set,  the  corresponding  supercontigs  or  genetigs  could  be  analyzed  in  order  to  enhance  the

phylogenetic signal contained in the MSAs.

Applying NextPyper to diploids

Our simulation showed that for diploids, NextPyper managed a better sequence recovery in

terms of sequence length than the other benchmarked methods outside the youngest neopolyploids

and could therefore be used as a drop-in replacement for existing pipelines even for non-polyploid

genomes. However, NextPyper adds several layers of computation that hamper its execution speed.

Yet, such extra analytical cost would be worthwhile in complex data generated by custom probes that

would target an extended paranome. Features of NextPyper that are tailored for homoeolog recovery,

will also improve paralog recovery. In case of in-paralogs, all copies of a given gene display similar

distances to the probe found at an outgroup position in absence of asymmetric evolutionary rates and

For Peer Review Only

generation step. Although MetaSPAdes assembles short contigs with the k-mer range enforced by

NextPyper, it generates a single assembly graph representation for the longest k-mer that was used

during the assembly. Because this assembly graph discards contigs that are less than about three-folds

the  k-mer  size  (around  250  bp  in  most  cases),  small  probes  are  not  present  in  the  graph  and  are

therefore removed from the SATs set. When no seed is obtained from graph exploration for a given

locus, a SATs set is made out of the corresponding probe sequence(s) used to design capture baits.

Unfortunately, in empirical conditions these sequences, too dissimilar to targets and only covering

exons, tend to be mis-aligned on the SAUTE’s graph and thus cannot function as seeds. Consequently,

NextPyper’s  improved  performances  in  homoeologs  separation  comes  at  the  expense  of  short

sequence  recovery.  We  argue  that  such  trade-off  would  not  impact  any  downstream  phylogenetic

analyses  as  these  short  probes  (as  short  as  60  nt  in  the  A353  set)  would  not  carry  abundant

By design, NextPyper curtails short probes recovery. This limitation comes from the SATs

would behave similarly to homoeologs.

evolutionary signal in the first place.

Unlike  other  pipelines  (HybPiper,  Captus),  NextPyper  does  not  offer  the  functionality  to

extract targets from genomic, transcriptomic data or organellar data. The sheer sequence volume in

genomics  data  would  overwhelm  NextPyper’s  capacities  and  organellar  data  from  genome  skims

would not be correctly assembled due to low read depth. We speculate that transcriptomic data would

be amenable to NextPyper analyses with moderate to large read volume, although the best recovery

rate would be mainly obtained for the most abundant transcripts.

http://mc.manuscriptcentral.com/systbiol

52

1403

1404

1405

1406

1407

1408

1409

1410

1411

1412

1413

1414

1415

1416

1417

1418

1419

1420

1422

1423

1424

1425

1426

1427

1428

1429

1430

1431

1432

1433

1434

1435

Systematic Biology

Page 54 of 79

CONCLUSION

NextPyper should enable a range of unique insights into broad and fine scale dynamics of

polyploid diversification and catalyse the development of methods which take full advantage of the

ability to reconstruct genome trees and species networks out of target capture data. Moreover, it will

allow deeper re-analysis of published raw  sequence reads to investigate allopolyploid history, but

also the detection of previously unknown autotetraploids and putative hybrids. As the field of targeted

sequencing is pivoting towards long read sequencing (e.g., Scheunert et al. 2023; Iyer et al. 2024),

the current burden of short read assembly of ohno/homoeologs will be greatly alleviated as the copy

separation occurs during long-read assembly. Yet, NextPyper would stay relevant to collect data from

historic museum samples, which can harbour low quantities of severely degraded DNA (Brewer et

al. 2019) that need to be processed with short-read sequencing.

This work was supported by the Czech Science Foundation (grant number 22-10464S to SVC and

YJKB) and (long-term research development project grant number RVO 67985939).

Computational resources were provided by the e-INFRA CZ project (ID:90254), supported by the

1421 Ministry of Education, Youth and Sports of the Czech Republic.

The python codes used to simulate the synthetic data and process the empirical data is provided on

Dryad at https://doi.org/10.5061/dryad.5tb2rbpm2.

FUNDING

ACKNOWLEDGEMENTS

For Peer Review Only

DATA AVAILABILITY

REFERENCES

Aguiar  D.,  Istrail  S.  2012.  HapCompass:  A  Fast  Cycle  Basis  Algorithm  for  Accurate

Haplotype Assembly of Sequence Data. J. Comput. Biol. 19:577–590.

Allio R., Schomaker-Bastos A., Romiguier J., Prosdocimi F., Nabholz B., Delsuc F. 2020.

MitoFinder:  Efficient  automated  large-scale  extraction  of  mitogenomic  data  in  target

enrichment phylogenomics. Mol. Ecol. Resour. 20:892–905.

Almeida-Silva F., Van de Peer Y. 2025. doubletrouble: an R/Bioconductor package for the

identification, classification, and analysis of gene and genome duplications. Bioinformatics.

41:btaf043.

http://mc.manuscriptcentral.com/systbiol

53

Page 55 of 79

Systematic Biology

1436

1437

1438

1439

1440

1441

1442

1443

1444

1445

1446

1447

1448

1449

1450

1451

1452

1453

1454

1455

1456

1457

1458

1459

1460

1461

1462

1463

1464

Ametrano C.G., Jensen J., Lumbsch H.T., Grewe F. 2025. UnFATE: A Comprehensive Probe

Set and Bioinformatics Pipeline for Phylogeny Reconstruction and Multilocus Barcoding of

Filamentous Ascomycetes (Ascomycota, Pezizomycotina). Syst. Biol.:syaf011.

Aroney S.T.N., Newell R.J.P., Nissen J.N., Camargo A.P., Tyson G.W., Woodcroft B.J. 2025.

CoverM: read alignment statistics for metagenomics. Bioinformatics. 41:btaf147.

Atta C.J., Yuan H., Li C., Arcila D., Betancur-R R., Hughes L.C., Ortí G., Tornabene L. 2022.

Exon-capture data and locus screening provide new insights into the phylogeny of flatfishes

(Pleuronectoidei). Mol. Phylogenet. Evol. 166:107315.

Barker M.S., Arrigo N., Baniaga A.E., Li Z., Levin D.A. 2016. On the relative abundance of

autopolyploids and allopolyploids. New Phytol. 210:391–398.

Bartoš O., Bohlen J., Šlechtová V.B., Kočí J., Röslein J., Janko K. 2023. Sequence capture:

Obsolete  or  irreplaceable?  A  thorough  validation  across  phylogenetic  distances  and  its

applicability to hybrids and allopolyploids. Mol. Ecol. Resour. 23:1348–1360.

Bankevich A., Nurk S., Antipov D., Gurevich A.A., Dvorkin M., Kulikov A.S., Lesin V.M.,

Nikolenko S.I., Pham S., Prjibelski A.D., Pyshkin A.V., Sirotkin A.V., Vyahhi N., Tesler G.,

Alekseyev M.A., Pevzner P.A. 2012. SPAdes: A New Genome Assembly Algorithm and Its

Applications to Single-Cell Sequencing. J. Comput. Biol. 19:455–477.

For Peer Review Only

Bechteler J., Peñaloza-Bojacá G., Bell D., Gordon Burleigh J., McDaniel S.F., Christine Davis

E., Sessa E.B., Bippus A., Christine Cargill D., Chantanoarrapint S., Draper I., Endara L.,

Forrest  L.L.,  Garilleti  R.,  Graham  S.W.,  Huttunen  S.,  Lazo  J.J.,  Lara  F.,  Larraín  J.,  Lewis

L.R., Long D.G., Quandt D., Renzaglia K., Schäfer-Verwimp A., Lee G.E., Sierra A.M., von

Konrat M., Zartman C.E., Pereira M.R., Goffinet B., Villarreal A. J.C. 2023. Comprehensive

phylogenomic  time  tree  of  bryophytes  reveals  deep  relationships  and  uncovers  gene

incongruences in the last 500 million years of diversification. Am. J. Bot. 110:e16249.

Bertrand  Y.J.K.,  Scheen  A.-C.,  Marcussen  T.,  Pfeil  B.E.,  De  Sousa  F.,  Oxelman  B.  2015.

Assignment  of  Homoeologs  to  Parental  Genomes  in  Allopolyploids  for  Species  Tree

Inference, with an Example from Fumaria (Papaveraceae). Syst. Biol. 64:448–471.

Bloesch Z., Nauheimer L., Elias Almeida T., Crayn D., Field A.R. 2022. HybPhaser identifies

hybrid evolution in Australian Thelypteridaceae. Mol. Phylogenet. Evol. 173:107526.

http://mc.manuscriptcentral.com/systbiol

54

1465

1466

1467

1468

1469

1470

1471

1472

1473

1474

1475

1476

1477

1478

1479

1480

1481

1482

1483

1484

1485

1486

1487

1488

1489

1490

1491

1492

1493

Systematic Biology

Page 56 of 79

Boratyn  G.M.,  Thierry-Mieg  J.,  Thierry-Mieg  D.,  Busby  B.,  Madden  T.L.  2019.  Magic-

BLAST, an accurate RNA-seq aligner for long and short reads. BMC Bioinformatics. 20:405.

Bradican J.P., Tomasello S., Boscutti F., Karbstein K., Hörandl E. 2023. Phylogenomics of

Southern European Taxa in the Ranunculus auricomus Species Complex: The Apple Doesn’t

Fall Far from the Tree. Plants. 12:3664.

Bragg J.G., Potter S., Bi K., Moritz C. 2016. Exon capture phylogenomics: efficacy across

scales of divergence. Mol. Ecol. Resour. 16:1059–1068.

Breinholt J.W., Carey S.B., Tiley G.P., Davis E.C., Endara L., McDaniel S.F., Neves L.G.,

Sessa E.B., von Konrat M., Chantanaorrapint S., Fawcett S., Ickert-Bond S.M., Labiak P.H.,

Larraín J., Lehnert M., Lewis L.R., Nagalingum N.S., Patel N., Rensing S.A., Testo W., Vasco

A.,  Villarreal  J.C.,  Williams  E.W.,  Burleigh  J.G.  2021.  A  target  enrichment  probe  set  for

resolving the flagellate land plant tree of life. Appl. Plant Sci. 9:e11406.

For Peer Review Only

Breinholt  J.W.,  Earl  C.,  Lemmon  A.R.,  Lemmon  E.M.,  Xiao  L.,  Kawahara  A.Y.  2018.

Resolving Relationships among the Megadiverse Butterflies and Moths with a Novel Pipeline

for Anchored Phylogenomics. Syst. Biol. 67:78–93.

Brewer G.E., Clarkson J.J., Maurin O., Zuntini A.R., Barber V., Bellot S., Biggs N., Cowan

R.S., Davies N.M.J., Dodsworth S., Edwards S.L., Eiserhardt W.L., Epitawalage N., Frisby

S., Grall A., Kersey P.J., Pokorny L., Leitch I.J., Forest F., Baker W.J. 2019. Factors Affecting

Targeted  Sequencing  of  353  Nuclear  Genes  From  Herbarium  Specimens  Spanning  the

Diversity of Angiosperms. Front. Plant Sci. 10:1102.

Bryant D., Bouckaert R., Felsenstein J., Rosenberg N.A., RoyChoudhury A. 2012. Inferring

Species  Trees  Directly  from  Biallelic  Genetic  Markers:  Bypassing  Gene  Trees  in  a  Full

Coalescent Analysis. Mol. Biol. Evol. 29:1917–1932.

Buchfink B., Reuter K., Drost H.-G. 2021. Sensitive protein alignments at tree-of-life scale

using DIAMOND. Nat. Methods. 18:366–368.

Camacho C., Coulouris G., Avagyan V., Ma N., Papadopoulos J., Bealer K., Madden T.L.

2009. BLAST+: architecture and applications. BMC Bioinformatics. 10:421.

Cao  M.D.,  Ganesamoorthy  D.,  Zhou  C.,  Coin  L.J.M.  2018.  Simulating  the  dynamics  of

targeted capture sequencing with CapSim. Bioinformatics. 34:873–874.

http://mc.manuscriptcentral.com/systbiol

55

Page 57 of 79

Systematic Biology

1494

1495

1496

1497

1498

1499

1500

1501

1502

1503

1504

1505

1506

1507

1508

1509

1510

1511

1512

1513

1514

1515

1516

1517

1518

1519

1520

1521

Chen  S.  2025.  fastp  1.0:  An  ultra-fast  all-round  tool  for  FASTQ  data  quality  control  and

preprocessing. iMeta. 4:e70078.

Chikhi  R.,  Medvedev  P.  2014.  Informed  and  automated  k-mer  size  selection  for  genome

assembly. Bioinformatics. 30:31–37.

Cock  P.J.A.,  Antao  T.,  Chang  J.T.,  Chapman  B.A.,  Cox  C.J.,  Dalke  A.,  Friedberg  I.,

Hamelryck T., Kauff F., Wilczynski B., de Hoon M.J.L. 2009. Biopython: freely available

Python  tools  for  computational  molecular  biology  and  bioinformatics.  Bioinformatics.

25:1422–1423.

Compeau P.E.C., Pevzner P.A., Tesler G. 2011. How to apply de Bruijn graphs to genome

assembly. Nat. Biotechnol. 29:987–991.

Conant  G.C.,  Birchler  J.A.,  Pires  J.C.  2014.  Dosage,  duplication,  and  diploidization:

clarifying the interplay of multiple models for duplicate gene evolution over time. Curr. Opin.

Plant Biol. 19:91–98.

For Peer Review Only

Cronn R., Knaus B.J., Liston A., Maughan P.J., Parks M., Syring J.V., Udall J. 2012. Targeted

enrichment strategies for next-generation plant biology. Am. J. Bot. 99:291–311.

Dabbaghie  F.,  Ebler  J.,  Marschall  T.  2022.  BubbleGun:  enumerating  bubbles  and

superbubbles in genome graphs. Bioinformatics. 38:4217–4219.

Edgar  R.C.  2010.  Search  and  clustering  orders  of  magnitude  faster  than  BLAST.

Bioinformatics. 26:2460–2461.

Faircloth B.C., McCormack J.E., Crawford N.G., Harvey M.G., Brumfield R.T., Glenn T.C.

2012.  Ultraconserved  Elements  Anchor  Thousands  of  Genetic  Markers  Spanning  Multiple

Evolutionary Timescales. Syst. Biol. 61:717–726.

Farhat  P.,  Mandáková  T.,  Divíšek  J.,  Kudoh  H.,  German  D.A.,  Lysak  M.A.  2023.  The

evolution of the hypotetraploid Catolobus pendulus genome - the poorly known sister species

of Capsella. Front. Plant Sci. 14:1165140.

Fedosov A.E., Zaharias P., Lemarcis T., Modica M.V., Holford M., Oliverio M., Kantor Y.I.,

Puillandre N. 2024. Phylogenomics of Neogastropoda: The Backbone Hidden in the Bush.

Syst. Biol. 73:521–531.

http://mc.manuscriptcentral.com/systbiol

56

1522

1523

1524

1525

1526

1527

1528

1529

1530

1531

1532

1533

1534

1535

1536

1537

1538

1539

1540

1541

1542

1543

1544

1545

1546

1547

1548

1549

1550

Systematic Biology

Page 58 of 79

Fierst  J.L.,  Murdock  D.A.  2017.  Decontaminating  eukaryotic  genome  assemblies  with

machine learning. BMC Bioinformatics. 18:533.

Freyman  W.A.,  Johnson  M.G.,  Rothfels  C.J.  2023.  homologizer:  Phylogenetic  phasing  of

gene copies into polyploid subgenomes. Methods Ecol. Evol. 14:1230–1244.

Glover N.M., Redestig H., Dessimoz C. 2016. Homoeologs: What Are They and How Do We

Infer Them? Trends Plant Sci. 21:609–621.

Gnirke A., Melnikov A., Maguire J., Rogov P., LeProust E.M., Brockman W., Fennell T.,

Giannoukos G., Fisher S., Russ C., Gabriel S., Jaffe D.B., Lander E.S., Nusbaum C. 2009.

Solution  hybrid  selection  with  ultra-long  oligonucleotides  for  massively  parallel  targeted

sequencing. Nat. Biotechnol. 27:182–189.

Griffin  P.C.,  Robin  C.,  Hoffmann  A.A.  2011.  A  next-generation  sequencing  method  for

overcoming  the  multiple  gene  copy  problem  in  polyploid  phylogenetics,  applied  to  Poa

grasses. BMC Biol. 9:19.

For Peer Review Only

Harris  C.R.,  Millman  K.J.,  van  der  Walt  S.J.,  Gommers  R.,  Virtanen  P.,  Cournapeau  D.,

Wieser E., Taylor J., Berg S., Smith N.J., Kern R., Picus M., Hoyer S., van Kerkwijk M.H.,

Brett M., Haldane A., del Río J.F., Wiebe M., Peterson P., Gérard-Marchant P., Sheppard K.,

Reddy  T.,  Weckesser  W.,  Abbasi  H.,  Gohlke  C.,  Oliphant  T.E.  2020.  Array  programming

with NumPy. Nature. 585:357–362.

Hatje K., Keller O., Hammesfahr B., Pillmann H., Waack S., Kollmar M. 2011. Cross-species

protein  sequence  and  gene  structure  prediction  with  fine-tuned  Webscipio  2.0  and  Scipio.

BMC Res. Notes. 4:265.

Hedtke  S.M.,  Morgan  M.J.,  Cannatella  D.C.,  Hillis  D.M.  2013.  Targeted  Enrichment:

Maximizing Orthologous Gene Comparisons across Deep Evolutionary Time. PLOS ONE.

8:e67908.

Henriksen R.A., Zhao L., Korneliussen T.S. 2023. NGSNGS: next-generation simulator for

next-generation sequencing data. Bioinformatics. 39:btad041.

Höhna S., Landis M.J., Heath T.A., Boussau B., Lartillot N., Moore B.R., Huelsenbeck J.P.,

Ronquist F. 2016. RevBayes: Bayesian Phylogenetic Inference Using Graphical Models and

an Interactive Model-Specification Language. Syst. Biol. 65:726–736.

http://mc.manuscriptcentral.com/systbiol

57

Page 59 of 79

Systematic Biology

1551

1552

1553

1554

1555

1556

1557

1558

1559

1560

1561

1562

1563

1564

1565

1566

1567

1568

1569

1570

1571

1572

1573

1574

1575

1576

1577

1578

1579

Hojsgaard D., Hörandl E. 2015. A little bit of sex matters for genome evolution in asexual

plants. Front. Plant Sci. 6.

Huson D.H., Bryant D. 2006. Application of Phylogenetic Networks in Evolutionary Studies.

Mol. Biol. Evol. 23:254–267.

Iyer  S.V.,  Goodwin  S.,  McCombie  W.R.  2024.  Leveraging  the  power  of  long  reads  for

targeted sequencing. Genome Res. 34:1701–1718.

Johnson  M.G.,  Gardner  E.M.,  Liu  Y.,  Medina  R.,  Goffinet  B.,  Shaw  A.J.,  Zerega  N.J.C.,

Wickett N.J. 2016. HybPiper: Extracting coding sequence and introns for phylogenetics from

high-throughput sequencing reads using target enrichment. Appl. Plant Sci. 4:1600016.

Johnson M.G., Pokorny L., Dodsworth S., Botigué L.R., Cowan R.S., Devault A., Eiserhardt

W.L., Epitawalage N., Forest F., Kim J.T., Leebens-Mack J.H., Leitch I.J., Maurin O., Soltis

D.E.,  Soltis  P.S.,  Wong  G.K.,  Baker  W.J.,  Wickett  N.J.  2019.  A  Universal  Probe  Set  for

Targeted Sequencing of 353 Nuclear Genes from Any Flowering Plant Designed Using k-

Medoids Clustering. Syst. Biol. 68:594–606.

Joyce  E.M.,  Schmidt-Lebuhn  A.N.,  Orel  H.K.,  Nge  F.J.,  Anderson  B.M.,  Hammer  T.A.,

McLay T.G.B. 2025. Navigating phylogenetic conflict and evolutionary inference in plants

with target-capture data. Aust. Syst. Bot. 38:SB24011.

Kadlec M., Bellstedt D.U., Maitre N.C.L., Pirie M.D. 2017. Targeted NGS for species level

phylogenomics: “made to measure” or “one size fits all”? PeerJ. 5:e3569.

For Peer Review Only

Kamaraj  U.S.,  Tan  J.H.,  Mei  O.X.,  Pan  L.,  Chawla  T.,  Uehara  A.,  Wang  L.-F.,  Ooi  E.E.,

Gubler D.J., Tissera H., Ng L.C., Wilder-Smith A., Sessions P.F. de, Barkham T., Anderson

D.E., Sessions O.M. 2019. Application of a targeted-enrichment methodology for full-genome

sequencing  of  Dengue  1-4,  Chikungunya  and  Zika  viruses  directly  from  patient  samples.

PLoS Negl. Trop. Dis. 13:e0007184.

Kamneva O.K., Syring J., Liston A., Rosenberg N.A. 2017. Evaluating allopolyploid origins

in strawberries (Fragaria) using haplotypes generated from target capture sequencing. BMC

Evol. Biol. 17:180.

Kang  D.D.,  Froula  J.,  Egan  R.,  Wang  Z.  2015.  MetaBAT,  an  efficient  tool  for  accurately

reconstructing single genomes from complex microbial communities. PeerJ. 3:e1165.

http://mc.manuscriptcentral.com/systbiol

58

1580

1581

1582

1583

1584

1585

1586

1587

1588

1589

1590

1591

1592

1593

1594

1595

1596

1597

1598

1599

1600

1601

1602

1603

1604

1605

1606

1607

1608

1609

1610

Systematic Biology

Page 60 of 79

Kates H.R., Johnson M.G., Gardner E.M., Zerega N.J.C., Wickett N.J. 2018. Allele phasing

has minimal impact on phylogenetic reconstruction from targeted nuclear gene sequences in

a case study of Artocarpus. Am. J. Bot. 105:404–416.

Katoh K., Standley D.M. 2013. MAFFT Multiple Sequence Alignment Software Version 7:

Improvements in Performance and Usability. Mol. Biol. Evol. 30:772–780.

Keller  O.,  Odronitz  F.,  Stanke  M.,  Kollmar  M.,  Waack  S.  2008.  Scipio:  Using  protein

sequences  to  determine  the  precise  exon/intron  structures  of  genes  and  their  orthologs  in

closely related species. BMC Bioinformatics. 9:278.

Larridon I., Villaverde T., Zuntini A.R., Pokorny L., Brewer G.E., Epitawalage N., Fairlie I.,

Hahn M., Kim J., Maguilla E., Maurin O., Xanthos M., Hipp A.L., Forest F., Baker W.J. 2020.

Tackling Rapid Radiations With Targeted Sequencing. Front. Plant Sci. 10.

Koch  M.A.,  Haubold  B.,  Mitchell-Olds  T.  2000.  Comparative  Evolutionary  Analysis  of

Chalcone  Synthase  and  Alcohol  Dehydrogenase  Loci  in  Arabidopsis,  Arabis,  and  Related

Genera (Brassicaceae). Mol. Biol. Evol. 17:1483–1498.

Köster  J.,  Rahmann  S.  2012.  Snakemake—a  scalable  bioinformatics  workflow  engine.

Bioinformatics. 28:2520–2522.

For Peer Review Only

Leal J.L., Milesi P., Hodková E., Zhou Q., James J., Eklund D.M., Pyhäjärvi T., Salojärvi J.,

Lascoux  M.  2024.  Complex  Polyploids:  Origins,  Genomic  Composition,  and  Role  of

Introgressed Alleles. Syst. Biol. 73:392–418.

Leebens-Mack  J.H.,  Barker  M.S.,  Carpenter  E.J.,  Deyholos  M.K.,  Gitzendanner  M.A.,

Graham S.W., Grosse I., Li Z., Melkonian M., Mirarab S., Porsch M., Quint M., Rensing S.A.,

Soltis D.E., Soltis P.S., Stevenson D.W., Ullrich K.K., Wickett N.J., DeGironimo L., Edger

P.P., Jordon-Thaden I.E., Joya S., Liu T., Melkonian B., Miles N.W., Pokorny L., Quigley C.,

Thomas  P.,  Villarreal  J.C.,  Augustin  M.M.,  Barrett  M.D.,  Baucom  R.S.,  Beerling  D.J.,

Benstein  R.M.,  Biffin  E.,  Brockington  S.F.,  Burge  D.O.,  Burris  J.N.,  Burris  K.P.,  Burtet-

Sarramegna V., Caicedo A.L., Cannon S.B., Çebi Z., Chang Y., Chater C., Cheeseman J.M.,

Chen T., Clarke N.D., Clayton H., Covshoff S., Crandall-Stotler B.J., Cross H., dePamphilis

C.W., Der J.P., Determann R., Dickson R.C., Di Stilio V.S., Ellis S., Fast E., Feja N., Field

K.J., Filatov D.A., Finnegan P.M., Floyd S.K., Fogliani B., García N., Gâteblé G., Godden

G.T., Goh F. (Qi Y., Greiner S., Harkess A., Heaney J.M., Helliwell K.E., Heyduk K., Hibberd

J.M., Hodel R.G.J., Hollingsworth P.M., Johnson M.T.J., Jost R., Joyce B., Kapralov M.V.,

http://mc.manuscriptcentral.com/systbiol

59

Page 61 of 79

Systematic Biology

1611

1612

1613

1614

1615

1616

1617

1618

1619

1620

1621

1622

1623

1624

1625

1626

1627

1628

1629

1630

1631

1632

1633

1634

1635

1636

1637

1638

1639

1640

1641

1642

1643

1644

574:679–685.

Kazamia E., Kellogg E.A., Koch M.A., Von Konrat M., Könyves K., Kutchan T.M., Lam V.,

Larsson A., Leitch A.R., Lentz R., Li F.-W., Lowe A.J., Ludwig M., Manos P.S., Mavrodiev

E.,  McCormick  M.K.,  McKain  M.,  McLellan  T.,  McNeal  J.R.,  Miller  R.E.,  Nelson  M.N.,

Peng Y., Ralph P., Real D., Riggins C.W., Ruhsam M., Sage R.F., Sakai A.K., Scascitella M.,

Schilling E.E., Schlösser E.-M., Sederoff H., Servick S., Sessa E.B., Shaw A.J., Shaw S.W.,

Sigel E.M., Skema C., Smith A.G., Smithson A., Stewart C.N., Stinchcombe J.R., Szövényi

P., Tate J.A., Tiebel H., Trapnell D., Villegente M., Wang C.-N., Weller S.G., Wenzel M.,

Weststrand S., Westwood J.H., Whigham D.F., Wu S., Wulff A.S., Yang Y., Zhu D., Zhuang

C., Zuidof J., Chase M.W., Pires J.C., Rothfels C.J., Yu J., Chen C., Chen L., Cheng S., Li J.,

Li R., Li X., Lu H., Ou Y., Sun X., Tan X., Tang J., Tian Z., Wang F., Wang J., Wei X., Xu

X., Yan Z., Yang F., Zhong X., Zhou F., Zhu Y., Zhang Y., Ayyampalayam S., Barkman T.J.,

Nguyen N., Matasci N., Nelson D.R., Sayyari E., Wafula E.K., Walls R.L., Warnow T., An

H., Arrigo N., Baniaga A.E., Galuska S., Jorgensen S.A., Kidder T.I., Kong H., Lu-Irving P.,

Marx H.E., Qi X., Reardon C.R., Sutherland B.L., Tiley G.P., Welles S.R., Yu R., Zhan S.,

Gramzow  L.,  Theißen  G.,  Wong  G.K.-S.,  One  Thousand  Plant  Transcriptomes  Initiative.

2019a.  One  thousand  plant  transcriptomes  and  the  phylogenomics  of  green  plants.  Nature.

For Peer Review Only

Leebens-Mack  J.H.,  Barker  M.S.,  Carpenter  E.J.,  Deyholos  M.K.,  Gitzendanner  M.A.,

Graham S.W., Grosse I., Li Z., Melkonian M., Mirarab S., Porsch M., Quint M., Rensing S.A.,

Soltis D.E., Soltis P.S., Stevenson D.W., Ullrich K.K., Wickett N.J., DeGironimo L., Edger

P.P., Jordon-Thaden I.E., Joya S., Liu T., Melkonian B., Miles N.W., Pokorny L., Quigley C.,

Thomas  P.,  Villarreal  J.C.,  Augustin  M.M.,  Barrett  M.D.,  Baucom  R.S.,  Beerling  D.J.,

Sarramegna V., Caicedo A.L., Cannon S.B., Çebi Z., Chang Y., Chater C., Cheeseman J.M.,

Chen T., Clarke N.D., Clayton H., Covshoff S., Crandall-Stotler B.J., Cross H., dePamphilis

C.W., Der J.P., Determann R., Dickson R.C., Di Stilio V.S., Ellis S., Fast E., Feja N., Field

K.J., Filatov D.A., Finnegan P.M., Floyd S.K., Fogliani B., García N., Gâteblé G., Godden

G.T., Goh F. (Qi Y., Greiner S., Harkess A., Heaney J.M., Helliwell K.E., Heyduk K., Hibberd

J.M., Hodel R.G.J., Hollingsworth P.M., Johnson M.T.J., Jost R., Joyce B., Kapralov M.V.,

Kazamia E., Kellogg E.A., Koch M.A., Von Konrat M., Könyves K., Kutchan T.M., Lam V.,

Larsson A., Leitch A.R., Lentz R., Li F.-W., Lowe A.J., Ludwig M., Manos P.S., Mavrodiev

E.,  McCormick  M.K.,  McKain  M.,  McLellan  T.,  McNeal  J.R.,  Miller  R.E.,  Nelson  M.N.,

Peng Y., Ralph P., Real D., Riggins C.W., Ruhsam M., Sage R.F., Sakai A.K., Scascitella M.,

Schilling E.E., Schlösser E.-M., Sederoff H., Servick S., Sessa E.B., Shaw A.J., Shaw S.W.,

http://mc.manuscriptcentral.com/systbiol

60

Benstein  R.M.,  Biffin  E.,  Brockington  S.F.,  Burge  D.O.,  Burris  J.N.,  Burris  K.P.,  Burtet-

1645

1646

1647

1648

1649

1650

1651

1652

1653

1654

1655

1656

1657

1658

1659

1660

1661

1662

1663

1664

1665

1666

1667

1668

1669

1670

1671

1672

1673

Systematic Biology

Page 62 of 79

Sigel E.M., Skema C., Smith A.G., Smithson A., Stewart C.N., Stinchcombe J.R., Szövényi

P., Tate J.A., Tiebel H., Trapnell D., Villegente M., Wang C.-N., Weller S.G., Wenzel M.,

Weststrand S., Westwood J.H., Whigham D.F., Wu S., Wulff A.S., Yang Y., Zhu D., Zhuang

C., Zuidof J., Chase M.W., Pires J.C., Rothfels C.J., Yu J., Chen C., Chen L., Cheng S., Li J.,

Li R., Li X., Lu H., Ou Y., Sun X., Tan X., Tang J., Tian Z., Wang F., Wang J., Wei X., Xu

X., Yan Z., Yang F., Zhong X., Zhou F., Zhu Y., Zhang Y., Ayyampalayam S., Barkman T.J.,

Nguyen N., Matasci N., Nelson D.R., Sayyari E., Wafula E.K., Walls R.L., Warnow T., An

H., Arrigo N., Baniaga A.E., Galuska S., Jorgensen S.A., Kidder T.I., Kong H., Lu-Irving P.,

Marx H.E., Qi X., Reardon C.R., Sutherland B.L., Tiley G.P., Welles S.R., Yu R., Zhan S.,

Gramzow  L.,  Theißen  G.,  Wong  G.K.-S.,  One  Thousand  Plant  Transcriptomes  Initiative.

2019b. One thousand plant transcriptomes and the phylogenomics of green plants. Nature.

574:679–685.

Lemarcis T., Blin A., Cariou M., Derzelle A., Farhat S., Fedosov A., Zaharias P., Zuccon D.,

Puillandre N. 2025. Too Far From Relatives? Impact of the Genetic Distance on the Success

of Exon Capture in Phylogenomics. Mol. Ecol. Resour. 25:e14064.

For Peer Review Only

Lemmon  E.M.,  Lemmon  A.R.  2013.  High-Throughput  Genomic  Data  in  Systematics  and

Phylogenetics. Annu. Rev. Ecol. Evol. Syst. 44:99–121.

Lemoine  F.,  Gascuel  O.  2021.  Gotree/Goalign:  toolkit  and  Go  API  to  facilitate  the

development of phylogenetic workflows. NAR Genomics Bioinforma. 3:lqab075.

Li C., Hofreiter M., Straube N., Corrigan S., Naylor G.J.P. 2013. Capturing Protein-Coding

Genes Across Highly Divergent Species. BioTechniques. 54:321–326.

Li D., Liu C.-M., Luo R., Sadakane K., Lam T.-W. 2015. MEGAHIT: an ultra-fast single-

node solution for large and complex metagenomics assembly via succinct de Bruijn graph.

Bioinformatics. 31:1674–1676.

Li  H.  2018.  Minimap2:  pairwise  alignment  for  nucleotide  sequences.  Bioinformatics.

34:3094–3100.

Li H. 2023. Protein-to-genome alignment with miniprot. Bioinformatics. 39:btad014.

Li  H.,  Durbin  R.  2009.  Fast  and  accurate  short  read  alignment  with  Burrows–Wheeler

transform. Bioinformatics. 25:1754–1760.

http://mc.manuscriptcentral.com/systbiol

61

Page 63 of 79

Systematic Biology

1674

1675

1676

1677

1678

1679

1680

1681

1682

1683

1684

1685

1686

1687

1688

1689

1690

1691

1692

1693

1694

1695

1696

1697

1698

1699

1700

1701

1702

Li H., Handsaker B., Wysoker A., Fennell T., Ruan J., Homer N., Marth G., Abecasis G.,

Durbin  R.,  1000  Genome  Project  Data  Processing  Subgroup.  2009.  The  Sequence

Alignment/Map format and SAMtools. Bioinformatics. 25:2078–2079.

Li  Z.,  McKibben  M.T.W.,  Finch  G.S.,  Blischak  P.D.,  Sutherland  B.L.,  Barker  M.S.  2021.

Patterns and Processes of Diploidization in Land Plants. Annu. Rev. Plant Biol. 72:387–410.

Liu Y., Johnson M.G., Cox C.J., Medina R., Devos N., Vanderpoorten A., Hedenäs L., Bell

N.E.,  Shevock  J.R.,  Aguero  B.,  Quandt  D.,  Wickett  N.J.,  Shaw  A.J.,  Goffinet  B.  2019.

Resolution  of  the  ordinal  phylogeny  of  mosses  using  targeted  exons  from  organellar  and

nuclear genomes. Nat. Commun. 10:1485.

Mai U., Mirarab S. 2018. TreeShrink: fast and accurate detection of outlier long branches in

collections of phylogenetic trees. BMC Genomics. 19:272.

For Peer Review Only

Mayer  C.,  Sann  M.,  Donath  A.,  Meixner  M.,  Podsiadlowski  L.,  Peters  R.S.,  Petersen  M.,

Meusemann K., Liere K., Wägele J.-W., Misof B., Bleidorn C., Ohl M., Niehuis O. 2016.

BaitFisher:  A  Software  Package  for  Multispecies  Target  DNA  Enrichment  Probe  Design.

Mol. Biol. Evol. 33:1875–1886.

McKenna A., Hanna M., Banks E., Sivachenko A., Cibulskis K., Kernytsky A., Garimella K.,

Altshuler  D.,  Gabriel  S.,  Daly  M.,  DePristo  M.A.  2010.  The  Genome  Analysis  Toolkit:  A

MapReduce framework for analyzing next-generation DNA sequencing data. Genome Res.

20:1297–1303.

Masters L.E., Tomaszewska P., Schwarzacher T., Hackel J., Zuntini A.R., Heslop-Harrison

P., Vorontsova M.S. 2024. Phylogenomic analysis reveals five independently evolved African

forage grass clades in the genus Urochloa. Ann. Bot. 133:725–742.

McLay  T.G.B.,  Birch  J.L.,  Gunn  B.F.,  Ning  W.,  Tate  J.A.,  Nauheimer  L.,  Joyce  E.M.,

Simpson L., Schmidt‐Lebuhn A.N., Baker W.J., Forest F., Jackson C.J. 2021. New targets

acquired:  Improving  locus  recovery  from  the  Angiosperms353  probe  set.  Appl.  Plant  Sci.

9:aps3.11420.

Mendez-Reneau  J.,  Gordon  Burleigh  J.,  Sigel  E.M.  2023.  Target  Capture  Methods  Offer

Insight into the Evolution of Rapidly Diverged Taxa and Resolve Allopolyploid Homeologs

in the Fern Genus Polypodium s.s. Syst. Bot. 48:96–109.

http://mc.manuscriptcentral.com/systbiol

62

1703

1704

1705

1706

1707

1708

1709

1710

1711

1712

1713

1714

1715

1716

1717

1718

1719

1720

1721

1722

1723

1724

1725

1726

1727

1728

1729

1730

1731

Systematic Biology

Page 64 of 79

Mitchell  N.,  Lewis  P.O.,  Lemmon  E.M.,  Lemmon  A.R.,  Holsinger  K.E.  2017.  Anchored

phylogenomics improves the resolution of evolutionary relationships in the rapid radiation of

Protea L. Am. J. Bot. 104:102–115.

Mohn  R.A.,  Yang  Y.  2026.  Origin  of  subgenomes  in  the  circumboreal,  allopolyploid,

carnivorous plant Drosera anglica. Am. J. Bot. 113:e70170.

Nauheimer L., Weigner N., Joyce E., Crayn D., Clarke C., Nargar K. 2021. HybPhaser: A

workflow for the detection and phasing of hybrids in target capture data sets. Appl. Plant Sci.

9.

Ning W., Meudt H.M., Nicolas A.N., Plunkett G.M., Heenan P.B., Lee W.G., Tate J.A. 2026.

Resolving  reticulate  evolutionary  histories  of  polyploid  species  of  Azorella  (Apiaceae)

endemic to New Zealand. Mol. Phylogenet. Evol. 214:108469.

Nicholls J.A., Pennington R.T., Koenen E.J., Hughes C.E., Hearn J., Bunnefeld L., Dexter

K.G., Stone G.N., Kidner C.A. 2015. Using targeted enrichment of nuclear genes to increase

phylogenetic  resolution

the  neotropical  rain  forest  genus  Inga  (Leguminosae:

Mimosoideae). Front. Plant Sci. 6.

in

For Peer Review Only

Nunes R., Storer C., Doleck T., Kawahara A.Y., Pierce N.E., Lohman D.J. 2022. Predictors

of sequence capture in a large-scale anchored phylogenomics project. Front. Ecol. Evol. 10.

Nurk S., Meleshko D., Korobeynikov A., Pevzner P.A. 2017. metaSPAdes: a new versatile

metagenomic assembler. Genome Res. 27:824–834.

Ortiz E.M., Höwener A., Shigita G., Raza M., Maurin O., Zuntini A., Forest F., Baker W.J.,

Schaefer  H.  2024.  A  novel  phylogenomics  pipeline  reveals  complex  pattern  of  reticulate

evolution in Cucurbitales. :2023.10.27.564367.

Otto S.P. 2007. The Evolutionary Consequences of Polyploidy. Cell. 131:452–462.

Otto  S.P.,  Whitton  J.  2000.  POLYPLOID  INCIDENCE  AND  EVOLUTION.  Annu.  Rev.

Genet. 34:401–437.

Oxelman  B.,  Brysting  A.K.,  Jones  G.R.,  Marcussen  T.,  Oberprieler  C.,  Pfeil  B.E.  2017.

Phylogenetics of Allopolyploids. Annu. Rev. Ecol. Evol. Syst. 48:543–557.

Patel N., Medina R., Williams L.D., Lemieux O., Goffinet B., Johnson M.G. 2023. Frequent

allopolyploidy with distant progenitors in the moss genera Physcomitrium and Entosthodon

http://mc.manuscriptcentral.com/systbiol

63

Page 65 of 79

Systematic Biology

1732

1733

1734

1735

1736

1737

1738

1739

1740

1741

1742

1743

1744

1745

1746

1747

1748

1749

1750

1751

1752

1753

1754

1755

1756

1757

1758

1759

(Funariaceae)  identified  via  subgenome  phasing  of  targeted  nuclear  genes.  Evolution.

77:2561–2575.

Patterson M., Marschall T., Pisanti N., van Iersel L., Stougie L., Klau G.W., Schönhuth A.

2015. WhatsHap: Weighted Haplotype Assembly for Future-Generation Sequencing Reads.

J. Comput. Biol. 22:498–509.

Piñeiro  C.,  Pichel  J.C.  2024.  Efficient  phylogenetic  tree  inference  for  massive  taxonomic

datasets: harnessing the power of a server to analyze 1 million taxa. GigaScience. 13:giae055.

Ramsey J., Schemske D.W. 2002. Neopolyploidy in Flowering Plants. Annu. Rev. Ecol. Evol.

Syst. 33:589–639.

Portik D.M., Smith L.L., Bi K. 2016. An evaluation of transcriptome-based exon capture for

frog phylogenomics across multiple scales of divergence (Class: Amphibia, Order: Anura).

Mol. Ecol. Resour. 16:1069–1083.

For Peer Review Only

Rautiainen  M.,  Marschall  T.  2020.  GraphAligner:  rapid  and  versatile  sequence-to-graph

alignment. Genome Biol. 21:253.

Raza M., Ortiz E.M., Schwung L., Shigita G., Schaefer H. 2023. Resolving the phylogeny of

Thladiantha (Cucurbitaceae) with three different target capture pipelines. BMC Ecol. Evol.

23:75.

Rognes  T.,  Flouri  T.,  Nichols  B.,  Quince  C.,  Mahé  F.  2016.  VSEARCH:  a  versatile  open

source tool for metagenomics. PeerJ. 4:e2584.

Scheunert A., Lautenschlager U., Ott T., Oberprieler C. 2023. Nano-Strainer: A workflow for

the identification of single-copy nuclear loci for plant systematic studies, using target capture

kits and Oxford Nanopore long reads. Ecol. Evol. 13:e10190.

Schmickl  R.,  Yant  L.  2021.  Adaptive  introgression:  how  polyploidy  reshapes  gene  flow

landscapes. New Phytol. 230:457–461.

Sigel E.M., Mendez-Reneau J.I., Sutherland B.L., Schwartsburd P.B., Holt S.D., Beck J.B.

2025. Being ghosted: determining the progenitor genomes and biogeographic origin of the

invasive fern giant salvinia. Biol. Invasions. 27:121.

http://mc.manuscriptcentral.com/systbiol

64

Rothfels C.J. 2021. Polyploid phylogenetics. New Phytol. 230:66–72.

1760

1761

1762

1763

1764

1765

1766

1767

1768

1769

1770

1771

1772

1773

1774

1775

1776

1777

1778

1779

1780

1781

1782

1783

1784

1785

1786

Systematic Biology

Page 66 of 79

Singh  U.,  Wurtele  E.S.  2021.  orfipy:  a  fast  and  flexible  tool  for  extracting  ORFs.

Bioinformatics. 37:3019–3020.

Slater  G.S.C.,  Birney  E.  2005.  Automated  generation  of  heuristics  for  biological  sequence

comparison. BMC Bioinformatics. 6:31.

Šlenker  M.,  Kantor  A.,  Marhold  K.,  Schmickl  R.,  Mandáková  T.,  Lysak  M.A.,  Perný  M.,

Caboňová M., Slovák M., Zozomová-Lihová J. 2021. Allele Sorting as a Novel Approach to

Resolving the Origin of Allotetraploids Using Hyb-Seq Data: A Case Study of the Balkan

Mountain Endemic Cardamine barbaraeoides. Front. Plant Sci. 12.

Stebbins G.L. 1971. Chromosomal evolution in higher plants. London: Edward Arnold Ltd.

Solís-Lemus  C.,  Bastide  P.,  Ané  C.  2017.  PhyloNetworks:  A  Package  for  Phylogenetic

Networks. Mol. Biol. Evol. 34:3292–3298.

Soltis  P.S.,  Soltis  D.E.  2016.  Ancient  WGD  events  as  drivers  of  key  innovations  in

angiosperms. Curr. Opin. Plant Biol. 30:159–165.

Souvorov A., Agarwala R. 2021. SAUTE: sequence assembly using target enrichment. BMC

Bioinformatics. 22:375.

Spielman  S.J.,  Wilke  C.O.  2015.  Pyvolve:  A  Flexible  Python  Module  for  Simulating

Sequences along Phylogenies. PLOS ONE. 10:e0139047.

For Peer Review Only

Steenwyk J.L., Buida T.J., Li Y., Shen X.-X., Rokas A. 2020. ClipKIT: A multiple sequence

alignment trimming software for accurate phylogenomic inference. PLOS Biol. 18:e3001007.

Sukumaran J., Holder M.T. 2010. DendroPy: a Python library for phylogenetic computing.

Bioinformatics. 26:1569–1571.

Thomas A.E., Igea J., Meudt H.M., Albach D.C., Lee W.G., Tanentzap A.J. 2021. Using target

sequence capture to improve the phylogenetic resolution of a rapid radiation in New Zealand

Veronica. Am. J. Bot. 108:1289–1306.

Tiley G.P., Crowl A.A., Manos P.S., Sessa E.B., Solís-Lemus C., Yoder A.D., Burleigh J.G.

2024.  Benefits  and  Limits  of  Phasing  Alleles  for  Network  Inference  of  Allopolyploid

Complexes. Syst. Biol. 73:666–682.

http://mc.manuscriptcentral.com/systbiol

65

Page 67 of 79

Systematic Biology

1787

1788

1789

1790

1791

1792

1793

1794

1795

1796

1797

1798

1799

1800

1801

1802

1803

1804

1805

1806

1807

1808

1809

1810

1811

1812

1813

1814

1815

1816

Tseng Y.-H., Kuo L.-Y., Borokini I., Fawcett S. 2024. The role of deep hybridization in fern

speciation: Examples from the Thelypteridaceae. Am. J. Bot. 111:e16388.

Tumescheit C., Firth A.E., Brown K. 2022. CIAlign: A highly customisable command line

tool to clean, interpret and visualise multiple sequence alignments. PeerJ. 10:e12983.

Virtanen P., Gommers R., Oliphant T.E., Haberland M., Reddy T., Cournapeau D., Burovski

E., Peterson P., Weckesser W., Bright J., van der Walt S.J., Brett M., Wilson J., Millman K.J.,

Mayorov N., Nelson A.R.J., Jones E., Kern R., Larson E., Carey C.J., Polat İ., Feng Y., Moore

E.W., VanderPlas J., Laxalde D., Perktold J., Cimrman R., Henriksen I., Quintero E.A., Harris

C.R.,  Archibald  A.M.,  Ribeiro  A.H.,  Pedregosa  F.,  van  Mulbregt  P.  2020.  SciPy  1.0:

fundamental algorithms for scientific computing in Python. Nat. Methods. 17:261–272.

Weitemier K., Straub S.C.K., Cronn R.C., Fishbein M., Schmickl R., McDonnell A., Liston

A.  2014.  Hyb-Seq:  Combining  target  enrichment  and  genome  skimming  for  plant

phylogenomics. Appl. Plant Sci. 2:1400042.

Wick R.R., Schultz M.B., Zobel J., Holt K.E. 2015. Bandage: interactive visualization of de

novo genome assemblies. Bioinformatics. 31:3350–3352.

For Peer Review Only

is  more

Wood T.E., Takebayashi N., Barker M.S., Mayrose I., Greenspoon P.B., Rieseberg L.H. 2009.

The frequency of polyploid speciation in vascular plants. Proc. Natl. Acad. Sci. 106:13875–

13879.

Woudstra  Y.,  Quatela  A.-S.,  Wagemaker  N.C.,  Ivanovic  S.,  Slotte  T.,  Meirmans  P.,

Gravendeel  B.,  Verhoeven  K.J.  2025.  “Universal  Hyb-Seq  kits  capture  considerable

intraspecific  variation:  Less

in  herbarium-inclusive  molecular  ecology.”

:2025.10.14.682325.

Yang  Z.,  Liang  L.,  Xiang  W.,  Wu  Q.,  Wang  L.,  Ma  Q.  2025.  Phylogenomic  analyses  re-

evaluate the backbone of Corylus and unravel extensive signals of reticulate evolution. Mol.

Phylogenet. Evol. 204:108293.

Zhang C., Nielsen R., Mirarab S. 2025. ASTER: A Package for Large-Scale Phylogenomic

Reconstructions. Mol. Biol. Evol. 42:msaf172.

Zuntini A.R., Carruthers T., Maurin O., Bailey P.C., Leempoel K., Brewer G.E., Epitawalage

N., Françoso E., Gallego-Paramo B., McGinnie C., Negrão R., Roy S.R., Simpson L., Toledo

Romero E., Barber V.M.A., Botigué L., Clarkson J.J., Cowan R.S., Dodsworth S., Johnson

http://mc.manuscriptcentral.com/systbiol

66

1817

1818

1819

1820

1821

1822

1823

1824

1825

1826

1827

1828

1829

1830

1831

1832

1833

1834

1835

1836

1837

1838

1839

1840

1841

1842

1843

1844

1845

1846

1847

1848

1849

1850

1851

Systematic Biology

Page 68 of 79

M.G., Kim J.T., Pokorny L., Wickett N.J., Antar G.M., DeBolt L., Gutierrez K., Hendriks

K.P., Hoewener A., Hu A.-Q., Joyce E.M., Kikuchi I.A.B.S., Larridon I., Larson D.A., de

Lírio E.J., Liu J.-X., Malakasi P., Przelomska N.A.S., Shah T., Viruel J., Allnutt T.R., Ameka

G.K., Andrew R.L., Appelhans M.S., Arista M., Ariza M.J., Arroyo J., Arthan W., Bachelier

J.B., Bailey C.D., Barnes H.F., Barrett M.D., Barrett R.L., Bayer R.J., Bayly M.J., Biffin E.,

Biggs N., Birch J.L., Bogarín D., Borosova R., Bowles A.M.C., Boyce P.C., Bramley G.L.C.,

Briggs M., Broadhurst L., Brown G.K., Bruhl J.J., Bruneau A., Buerki S., Burns E., Byrne

M., Cable S., Calladine A., Callmander M.W., Cano Á., Cantrill D.J., Cardinal-McTeague

W.M., Carlsen M.M., Carruthers A.J.A., de Castro Mateo A., Chase M.W., Chatrou L.W.,

Cheek  M.,  Chen  S.,  Christenhusz  M.J.M.,  Christin  P.-A.,  Clements  M.A.,  Coffey  S.C.,

Conran J.G., Cornejo X., Couvreur T.L.P., Cowie I.D., Csiba L., Darbyshire I., Davidse G.,

Davies N.M.J., Davis A.P., van Dijk K., Downie S.R., Duretto M.F., Duvall M.R., Edwards

S.L., Eggli U., Erkens R.H.J., Escudero M., de la Estrella M., Fabriani F., Fay M.F., Ferreira

P. de L., Ficinski S.Z., Fowler R.M., Frisby S., Fu L., Fulcher T., Galbany-Casals M., Gardner

E.M., German D.A., Giaretta A., Gibernau M., Gillespie L.J., González C.C., Goyder D.J.,

Graham  S.W.,  Grall  A.,  Green  L.,  Gunn  B.F.,  Gutiérrez  D.G.,  Hackel  J.,  Haevermans  T.,

Haigh A., Hall J.C., Hall T., Harrison M.J., Hatt S.A., Hidalgo O., Hodkinson T.R., Holmes

G.D.,  Hopkins  H.C.F.,  Jackson  C.J.,  James  S.A.,  Jobson  R.W.,  Kadereit  G.,  Kahandawala

I.M.,  Kainulainen  K.,  Kato  M.,  Kellogg  E.A.,  King  G.J.,  Klejevskaja  B.,  Klitgaard  B.B.,

For Peer Review Only

Lu-Irving  P.,  Luber  J.,  Lucas  E.J.,  Luján  M.,  Lum  M.,  Macfarlane  T.D.,  Magdalena  C.,

Mansano  V.F.,  Masters  L.E.,  Mayo  S.J.,  McColl  K.,  McDonnell  A.J.,  McDougall  A.E.,

McLay T.G.B., McPherson H., Meneses R.I., Merckx V.S.F.T., Michelangeli F.A., Mitchell

J.D.,  Monro  A.K.,  Moore  M.J.,  Mueller  T.L.,  Mummenhoff  K.,  Munzinger  J.,  Muriel  P.,

Murphy  D.J.,  Nargar  K.,  Nauheimer  L.,  Nge  F.J.,  Nyffeler  R.,  Orejuela  A.,  Ortiz  E.M.,

Palazzesi L., Peixoto A.L., Pell S.K., Pellicer J., Penneys D.S., Perez-Escobar O.A., Persson

Bourret É., Lewis G.P., Li D.-Z., Li L., Liede-Schumann S., Livshultz T., Lorence D., Lu M.,

Klopper  R.R.,  Knapp  S.,  Koch  M.A.,  Leebens-Mack  J.H.,  Lens  F.,  Leon  C.J.,  Léveillé-

C., Pignal M., Pillon Y., Pirani J.R., Plunkett G.M., Powell R.F., Prance G.T., Puglisi C., Qin

M., Rabeler R.K., Rees P.E.J., Renner M., Roalson E.H., Rodda M., Rogers Z.S., Rokni S.,

Rutishauser R., de Salas M.F., Schaefer H., Schley R.J., Schmidt-Lebuhn A., Shapcott A., Al-

Shehbaz I., Shepherd K.A., Simmons M.P., Simões A.O., Simões A.R.G., Siros M., Smidt

E.C.,  Smith  J.F.,  Snow  N.,  Soltis  D.E.,  Soltis  P.S.,  Soreng  R.J.,  Sothers  C.A.,  Starr  J.R.,

Stevens P.F., Straub S.C.K., Struwe L., Taylor J.M., Telford I.R.H., Thornhill A.H., Tooth I.,

Trias-Blasi A., Udovicic F., Utteridge T.M.A., Del Valle J.C., Verboom G.A., Vonow H.P.,

Vorontsova  M.S.,  de  Vos  J.M.,  Al-Wattar  N.,  Waycott  M.,  Welker  C.A.D.,  White  A.J.,

http://mc.manuscriptcentral.com/systbiol

67

Page 69 of 79

Systematic Biology

1852

1853

1854

1855

1856

Wieringa J.J., Williamson L.T., Wilson T.C., Wong S.Y., Woods L.A., Woods R., Worboys

S., Xanthos M., Yang Y., Zhang Y.-X., Zhou M.-Y., Zmarzty S., Zuloaga F.O., Antonelli A.,

Bellot  S.,  Crayn  D.M.,  Grace  O.M.,  Kersey  P.J.,  Leitch  I.J.,  Sauquet  H.,  Smith  S.A.,

Eiserhardt W.L., Forest F., Baker W.J. 2024. Phylogenomics and the rise of the angiosperms.

Nature. 629:843–850.

For Peer Review Only

http://mc.manuscriptcentral.com/systbiol

68

Systematic Biology

Page 70 of 79

1

2

3

4

5

6

Supplementary materials for:

Stay  on  Target!  NextPyper:  a  Pipeline  for  Assembling  Target  Capture  Data  in

Polyploids

NextPyper benchmarking

The jupyter notebook detailing how the simulated sequences were generated and analyzed is

found on Dryad under the name ‘Simulation_notebook’.

under the name ‘Azorella_notebook’.

The jupyter notebook detailing most of the steps of the empirical analysis is found on Dryad

7 When running NextPyper on the simulated data, we set the depth filter to absolute mode, with

a threshold of 4. The default mode uses a dynamic depth filter that automatically calculates the

depth threshold from the structure of the dataset. Such an approach is not suitable for simulated

data  where  the  uniform  coverage  tends  to  produce  very  narrow  distributions,  which  in  turn

filters out an excessive amount of sequences. Additionally, since the simulated dataset does not

include  off-targets,  we  set  “filter_low_dp_comps”  to  false,  which  turns  off  a  depth-based

heuristic that detects and filters off-target components during SAT assembly.

Building the Azorella subgenome tree

For Peer Review Only

BioProject  PRJNA885464  (https://www.ncbi.nlm.nih.gov/bioproject/PRJNA885464/)  and

processed with NextPyper using default parameter settings. Exonic alignments generated by

NextPyper  for  the  small  set  (see  main  manuscript)  were  processed  by  filtering  out  small

scaffolds that spanned less than a fifth of the length of the alignment or were less than 100

nucleotides (nt) in length. Following this filtering, we preserved alignments containing more

than  30  sequences  and  aligned  them  with  MAFFT  using  parameters  suited  for  fragmented

assemblies  (‘--ep  0  --genafpair  --maxiterate  1000  --reorder’).  We  further  cropped  poorly

aligned  sequence  ends  and  removed  sequences  that  were  too  divergent  or  too  short  with

CIAlign  (Tumescheit  et  al.  2022)  (‘-crop_ends  --crop_divergent  --remove_short’).  We  then

trimmed gappy sites with ClipKit (‘-m smart-gap’) (Steenwyk et al. 2020) and built preliminary

The target enrichment sequencing data were downloaded from the NCBI

8

9

10

11

12

13

14

15

16

17

18

19

20

21

22

23

24

25

26

27

28 multi-labelled bifurcating gene trees (MUL-trees) with VeryFastTree (Piñeiro and Pichel 2024)

29

(‘-nt  -pseudo  -gtr  -gamma  -nosupport’).  Abnormal  long  branches  within  ingroups  were

http://mc.manuscriptcentral.com/systbiol

1

Page 71 of 79

Systematic Biology

30

31

32

detected with TreeShrink (Mai and Mirarab 2018) with centroid rerooting (‘--centroid’) and

their corresponding sequences were removed from the Multiple sequence alignments (MSAs).

Postprocessed MSAs were realigned and their gene tree constructed as before. The root of a

33 MUL-tree  was  temporarily  set  with  toytree  (Eaton  2020)  on  the  most  divergent  outgroup

34

35

36

37

38

39

40

41

42

43

44

45

46

47

48

49

50

51

52

53

54

55

56

57

58

59

60

61

62

sequence within each alignment; in absence of outgroup we used the most divergent ingroup

sequence. Divergence was computed as the sequences pair-wise distances using the K2p model

in Goalign (Lemoine and Gascuel 2021).  We detected outparalogs, i.e., copies that emerged

from a duplication that predated the ingroup diversification (Sonnhammer and Koonin 2002),

by implementing a procedure inspired by TreSpEx (Struck 2014) that split the MUL-tree at

internal  branches  that  were  longer  than  a  user  defined  threshold.  At  a  given  tree,  we  first

computed the minimum distance between the leaves and the selected outgroup and defined the

length  threshold  as  three  times  the  minimum  distance.  Internal  branches  longer  than  the

threshold  were  pruned  using  toytree,  creating  one  or  several  subtrees.  The  corresponding

sequences were grouped according to subtree membership. When a group ended up without an

outgroup  sequence,  it  received  an  outgroup  copy  from  a  different  group,  if  the  outgroup

sequence  was  present.  In  case  of  several  outgroup  sequences,  we  passed  the  least  distant

sequences as measured with the K2p distance. After outparalogy inference, alignments could

still  contain  inparalogs  that  originated  from  duplications  that  happened  after  the  clade’s

diversification  (Sonnhammer  and  Koonin  2002),  alleles  and  multiple  variants  due  to

sequencing  errors.  Supernumerary  copies  were  randomly  discarded  in  order  to  adjust  the

For Peer Review Only

nt. After realignment, the phasing of gene copies across loci into subgenomes was performed

within  the  Bayesian  framework  with  the  homologizer  (Freyman  et  al.  2023)  method  in

RevBayes (Höhna et al. 2016). As convergence of the Markov chain Monte Carlo (MCMC)

chain  was  not  achievable  in  a  reasonable  number  of  generations  with  the  full  dataset,  we

analysed  batches  of  53  alignments.  We  needed  to  include  common  reference  alignments  in

each batch that could link the subgenome assignment between batches. The minimum number

of  alignments  that  covered  all  expected  homoeologs  was  four.  In  order  to  establish

correspondences between batches, these four alignments were always included. We used the

template available from github.com/wf8/homeolog_phasing to prepare a RevBayes control file

containing prior associations between homoeolog sequences and subgenomes for each sample,

proposal frequencies for swapping homoeologs between subgenomes, and standard priors for

http://mc.manuscriptcentral.com/systbiol

2

We obtained 283 alignments containing at least 20 sequences that were longer than 100

number of homoeologs in each alignment to the known ploidal levels.

Systematic Biology

Page 72 of 79

63

64

65

66

67

68

a  GTR  (general  time-reversible)  substitution  model.  The  MCMC  was  run  for  100,000

generations. We varied the burn-in value for each individual analysis by visually confirming

chains’  convergence  in  Tracer  (Rambaut  et  al.  2018)  and  checking  that  for  each  batch  the

effective sample sizes exceeded 200. At least 25% of the samples were discarded, but in some

instances the chain found a local optimum late in the run. In such a case, we visually identified

the plateau and set the burn-in value accordingly. When a batch did not read convergence, the

69 MCMC  was  re-run  for  200,000  generations  and  checked  again  for  convergence.  Using  the

75 ModelFinder (Kalyaanamoorthy et al. 2017), exhaustive tree search mode (‘--allnni’) and 1000

common alignments of the first batch as a phasing reference, we could rename all homoeolog

sequences in order to consistently follow the same subgenome across batches. For each gene

copy, we computed the joint maximum a posteriori (MAP) phase assignment and discarded

genes  with  MAP  score  below  0.7.  From  the  phased  alignments,  the  final  MUL-trees  were

constructed  with  IQ-TREE  2  (Minh  et  al.  2020)  with  automatic  model  detection  via

ultrafast bootstrap (Hoang et al. 2018) replicates (‘-B 1000’) with the ‘-bnni’ option activate in

order to reduce the risk of overestimating branch supports. A final round of site cleaning was

performed during the IQ-TREE using the trimmed log-likelihood method (Liu et al. 2025) to

remove the 2% of sites with the lowest log-likelihood values (‘--robust-phy 0.98 -wsl’). Gene

trees were rooted on the outgroup using GNU parallel (Tange 2011) and the root_tree function

of  PhyKIT  (Steenwyk  et  al.  2021).  The  subgenome  tree  was  inferred  with  ASTRAL-Pro  3

(Zhang et al. 2025). We calculated both the number of concordant and discordant bipartitions

on  each  node  of  the  subgenome  tree  and  visualized  concordance  and  conflict  with

For Peer Review Only

K-mer selection heuristic for the SAUTE assembly

phypartspiecharts.py and minorityreport.py (github.com/mossmatters/phyloscripts).

At shallow read coverages, only a small fraction of all the possible

k-mers that are present in a locus is actually generated. With such

a limitation in place, the small fraction does not enable all the k-

70

71

72

73

74

76

77

78

79

80

81

82

83

84

85

86

87

88

89

90 mer reads to overlap with their adjoining k-mer in the locus by k −

91

92

93

1.  Consequently,  reads  from  the  same  locus  fail  to  create

connections  in  the  De  Bruijn  graph,  which  in  turn  results  in  a

fragmented  assembly.  The  common  solution  to  the  fragmentation

http://mc.manuscriptcentral.com/systbiol

3

Page 73 of 79

Systematic Biology

94

95

96

97

issue  is  to  use  a  smaller  k-mer  size,  which  allows  the  resulting

smaller k-mer set to represent all possible k-mers that are present

in the locus.

Thus, we devised a heuristic that computes the k-mer sizes to use, targeting a given k-

98 mer  coverage  for  both  SAUTE’s  primary  and  secondary  kmers.  From  the  classic  k-mer

99

coverage formula, where 𝐶 is the mean coverage, 𝐿 is the mean read size, and 𝑘 is the k-mer

100

size:

110 mers).

101

102

103

104

105

106

107

108

109

111

112

113

114

115

116

117

118

119

120

If we solve (1) for 𝑘, we obtain:

𝐶𝑘―𝑚𝑒𝑟 = 𝐶𝑟𝑒𝑎𝑑𝑠

𝑘  = 1 +𝐿  1  ―  𝐶𝑘―𝑚𝑒𝑟
𝐶𝑟𝑒𝑎𝑑𝑠

 (1)

 (2)

𝐿―𝑘+1
𝐿

For Peer Review Only

Depth filtering of sequences

Given a target k-mer coverage for both primary and secondary k-mers (by default 15 and 30),

NextPyper uses equation (2) to compute the k-mer sizes to use, considering the observed mean

read length and read coverage of the sample. The resulting k-mer sizes are adjusted to fulfill

the following conditions: i) they are odd values; ii) they are bigger than a minimum size (by

default, 49 for primary and 21 for secondary k-mers); and iii) they are contained within a range

of the mean read length (by default, 0.35L - 0.6L for primary and 0.1L - 0.2L for secondary k-

NextPyper’s depth filter, used at SATs and homologs filtering steps, provides 3 modes

for  filtering  sequences  based  on  observed  coverage  information:  Absolute,  Relative,  and

Dynamic.

1. Absolute mode: Sequences are filtered if their mean coverage is below a fixed minimum

threshold that can be modified by the user.

2. Relative  mode:  A  given  proportion  of  the  least  covered  sequences  is  filtered.  The

proportion can be changed by the user.

3. Dynamic mode: A hard threshold is computed from the sequences’ depth distribution

as follows: 𝑚edian(depths)  ― 𝛽 ∗𝑠td(depths), where 𝛽 controls the stringency of the

http://mc.manuscriptcentral.com/systbiol

4

121

122

123

124

125

126

127

128

129

130

131

132

133

134

135

136

137

138

139

140

141

142

143

144

145

146

147

Systematic Biology

Page 74 of 79

filter (by default 2). To make the filter more robust to outliers, the top and bottom 5%

of the depth distribution are excluded from the computation. Then, sequences with a

depth below the computed threshold are filtered out.

REFERENCES

Eaton D.A.R. 2020. Toytree: A minimalist tree visualization and manipulation library

for Python. Methods Ecol. Evol. 11:187–191.

Freyman W.A., Johnson M.G., Rothfels C.J. 2023. homologizer: Phylogenetic phasing

of gene copies into polyploid subgenomes. Methods Ecol. Evol. 14:1230–1244.

Hoang D.T., Chernomor O., von Haeseler A., Minh B.Q., Vinh L.S. 2018. UFBoot2:

Improving the Ultrafast Bootstrap Approximation. Mol. Biol. Evol. 35:518–522.

For Peer Review Only

Kalyaanamoorthy S., Minh B.Q., Wong T.K.F., von Haeseler A., Jermiin L.S. 2017.

ModelFinder: fast model selection for accurate phylogenetic estimates. Nat. Methods.

14:587–589.

Lemoine  F.,  Gascuel  O.  2021.  Gotree/Goalign:  toolkit  and  Go  API  to  facilitate  the

development of phylogenetic workflows. NAR Genomics Bioinforma. 3:lqab075.

Höhna S., Landis M.J., Heath T.A., Boussau B., Lartillot N., Moore B.R., Huelsenbeck

J.P., Ronquist F. 2016. RevBayes: Bayesian Phylogenetic Inference Using Graphical

Models and an Interactive Model-Specification Language. Syst. Biol. 65:726–736.

Liu Q., Minh B.Q., Lanfear R., Charleston M.A., Richards S.A., Holland B.R. 2025.

Robust Phylogenetics. :2025.04.01.646540.

Mai  U.,  Mirarab  S.  2018.  TreeShrink:  fast  and  accurate  detection  of  outlier  long

branches in collections of phylogenetic trees. BMC Genomics. 19:272.

Minh  B.Q.,  Schmidt  H.A.,  Chernomor  O.,  Schrempf  D.,  Woodhams  M.D.,  von

Haeseler  A.,  Lanfear  R.  2020.  IQ-TREE  2:  New  Models  and  Efficient  Methods  for

Phylogenetic Inference in the Genomic Era. Mol. Biol. Evol. 37:1530–1534.

5

http://mc.manuscriptcentral.com/systbiol

Page 75 of 79

Systematic Biology

148

149

150

151

152

153

154

155

156

157

158

159

160

161

162

163

164

165

166

167

168

169

170

171

172

173

Piñeiro  C.,  Pichel  J.C.  2024.  Efficient  phylogenetic  tree  inference  for  massive

taxonomic  datasets:  harnessing  the  power  of  a  server  to  analyze  1  million  taxa.

GigaScience. 13:giae055.

Rambaut  A.,  Drummond  A.J.,  Xie  D.,  Baele  G.,  Suchard  M.A.  2018.  Posterior

Summarization in Bayesian Phylogenetics Using Tracer 1.7. Syst. Biol. 67:901–904.

Sonnhammer  E.L.L.,  Koonin  E.V.  2002.  Orthology,  paralogy  and  proposed

classification for paralog subtypes. Trends Genet. 18:619–620.

36.

10:e12983.

Steenwyk J.L., Buida T.J. III, Labella A.L., Li Y., Shen X.-X., Rokas A. 2021. PhyKIT:

a  broadly  applicable  UNIX  shell  toolkit  for  processing  and  analyzing  phylogenomic

data. Bioinformatics. 37:2325–2331.

Steenwyk  J.L.,  Buida  T.J.,  Li  Y.,  Shen  X.-X.,  Rokas  A.  2020.  ClipKIT:  A  multiple

sequence  alignment  trimming  software  for  accurate  phylogenomic  inference.  PLOS

Biol. 18:e3001007.

Struck  T.H.  2014.  TreSpEx–-Detection  of  Misleading  Signal  in  Phylogenetic

Reconstructions Based on Tree Information. Evol. Bioinforma. 10:EBO.S14239.

Tange O. 2011. GNU Parallel: The Command-Line Power Tool. Login USENIX Mag.

For Peer Review Only

Tumescheit C., Firth A.E., Brown K. 2022. CIAlign: A highly customisable command

line  tool  to  clean,  interpret  and  visualise  multiple  sequence  alignments.  PeerJ.

Zhang  C.,  Nielsen  R.,  Mirarab  S.  2025.  ASTER:  A  Package  for  Large-Scale

Phylogenomic Reconstructions. Mol. Biol. Evol. 42:msaf172.

SUPPLEMENTARY TABLES

Table S1. Programs used in NextPyper’s workflow v.1.0. For each program we indicate

the SnakeMake rule(s) that rely on it, the program’s version and the URL.

http://mc.manuscriptcentral.com/systbiol

6

174

175

176

177

178

179

180

181

182

183

184

185

186

187

188

189

190

191

192

193

194

195

196

197

198

199

200

201

202

203

Systematic Biology

Page 76 of 79

Table  S2.  Software  used  for  the  benchmarking  and  the  evaluation  of  NextPyper  on

empirical  data.  For  each  program  we  indicate  the  program’s  version  and  the  URL.

Tables  S3-S8.  Comparison  of  MetaSPades  and  MEGAHIT  on  their  abilities  to

assemble polyploid simulated data (see main text for a description of the simulation)

across five read coverages (6, 10×, 20×, 30×, 50×). We compared the assemblies against

the gold standard sequences (from which the reads had been simulated) using QUAST.

octoploid (S6), a decaploid (S7) and a dodecaploid (S8)

dodecaploid accession across all simulated read coverages and tree depths.

Table S9. Pearson’s r between gene length and NextPyper recovery rate for the single

We selected a single representative of each ploidal level (always the ‘A’ taxon). We

report  QUAST  metrics  for  a  diploid  (S3),  a  tetraploid  (S4),  an  hexaploid  (S5),  an

Table S10. Impact of the SAUTE seed coverage threshold on the assembly using the

Azorella  small  empirical  set.  We  report  for  each  sample,  its  ploidy,  the  number  of

For Peer Review Only

recovered sequences, their N50, the number of covered loci, the number of loci that are

affected by tribbles and the total tribble count. Subtables labelled with ‘no-reassembly’

were  performed  without  doing  a  second  assembly  step  to  handle  the  tribbles.  In  the

t=0.2 experiment, SAUTE seed coverage was lowered to 20%. The t=0.5 reports the

results for the default seed coverage of 50%. The other two subtables report the results

of experiments that include a first assembly with t=0.2 and a second re-assembly with

assembly by either lowering it to 70% of the primary assembly k-mer (k=0.7) or by

keeping the same k-mer length for both the initial assembly and re-assembly (k=1.0).

Here, we report the number of tribble affected loci and total tribble count separately for

higher  seed  coverage  of  50%  (t’=0.5).  Here,  we  varied  the  k-mer  length  of  the  re-

the primary assembly and the re-assembly.

Table S11. Table presenting the results of a NextPyper run on the Azorella empirical

dataset, using either the complete set of samples (large dataset including 112 samples),

or a subset of 20 samples (small dataset). We report for each sample common to both

datasets,  its  ploidy,  the  number  of  recovered  sequences,  their  N50,  the  number  of

covered loci, the number of loci that are affected by tribbles and the total tribble count.

http://mc.manuscriptcentral.com/systbiol

7

Page 77 of 79

Systematic Biology

204

205

206

207

208

209

210

211

212

213

214

215

216

217

218

219

220

221

222

223

224

225

226

227

228

229

230

231

232

Table  S12.  Table  presenting  the  results  of  a  NextPyper  run  on  the  large  Azorella

empirical dataset (112 samples), using either the default settings that cap the number of

variants originating from the same assembly graph component to 10 or using ploidal

information. In the latter case, the threshold was set to half the ploidy, e.g., a maximum

of five variants was kept for a given component in a decaploid. The selected variants

have  the  highest  k-mer  coverage.  Variants  of  the  same  length  are  not  counted  as

different sequences, despite having different k-mer coverages, and are deemed allelic

variants instead. Allelic variant sets are typically downsized to a single single per set

number of loci that are affected by tribbles and the total tribble count.

during the allele collapse step. We report for each sample common to both datasets, its

ploidy, the number of recovered sequences, their N50, the number of covered loci, the

SUPPLEMENTARY FIGURES

For Peer Review Only

Figure  S1.  An  empirical  example  of  a  component  that  produces  chimeric  scaffolds.

The component originates from a SAUTE assembly of a decaploid sample from the

Azorella  dataset.  It  is  resolved  into  five  bona  fide  sequences  (green  paths)  and  four

chimeric sequences (red paths). Each scaffold is produced by combining a short and a

long node. Chimera are induced by the creation of three spurious nodes (in yellow) that

force  the  combination  of  short  and  long  nodes  from  different  homoeologs.  K-mer

Figure  S2.  Genome  tree  from  (Bertrand  et  al.  2015)  used  as  template  for  gene  tree

simulation.  Tip  names  indicate  the  ploidy  of  the  sample  and  the  copy  index  of  the

coverage and node length are indicated above the nodes.

subgenome. The scale bar is in year units.

Figure S3. Simulation results for the benchmarked pipelines at a low tree-depth of 1.0

Myr for the continuous dataset.

Figure S4. Simulation results for the benchmarked pipelines at a low tree-depth of 1.5

Myr for the continuous dataset.

Figure S5. Simulation results for the benchmarked pipelines at an intermediate tree-

depth of 7.0 Myr for the continuous dataset.

http://mc.manuscriptcentral.com/systbiol

8

233

234

235

236

237

238

239

240

241

242

243

244

245

246

247

248

249

250

251

252

253

254

255

256

257

258

Systematic Biology

Page 78 of 79

Figure S6. Simulation results for the benchmarked pipelines at an intermediate tree-

depth of 10.0 Myr for the continuous dataset.

Figure S7. Simulation results for the benchmarked pipelines at an intermediate tree-

depth of 15.0 Myr for the continuous dataset.

Figure  S8.  Simulation  results  for  the  benchmarked  pipelines  at  a  high  tree-depth  of

30.0 Myr for the continuous dataset.

of 0.5 Myr for the single-split dataset.

of 50.0 Myr for the continuous dataset.

of 40.0 Myr for the continuous dataset.

Figure S12. Simulation results for the benchmarked pipelines at a low tree-depth of 1.0

Figure S13. Simulation results for the benchmarked pipelines at a low tree-depth of 1.5

Figure S9. Simulation results for the benchmarked pipelines at a very high tree-depth

Figure S11. Simulation results for the benchmarked pipelines at a shallow tree-depth

Figure S10. Simulation results for the benchmarked pipelines at a very high tree-depth

For Peer Review Only

Myr for the single-split dataset.

Myr for the single-split dataset.

Figure S14. Simulation results for the benchmarked pipelines at an intermediate tree-

depth of 3.0 Myr for the single-split dataset. Notice that the 3.0 Myr benchmark has

moved  from  the  low  tree-depth  category  in  the  continuous  simulation  to  the

intermediate depth category for the single and double-split simulations. The reason is

that  the  additional  simulations  do  not  model  higher  substitution  rate  introns  and  the

template gene trees are therefore shorter.

Figure S15. Simulation results for the benchmarked pipelines at an intermediate tree-

depth of 5.0 Myr for the single-split dataset.

Figure S15. Simulation results for the benchmarked pipelines at an intermediate tree-

depth of 7.0 Myr for the single-split dataset.

http://mc.manuscriptcentral.com/systbiol

9

Page 79 of 79

Systematic Biology

259

260

261

262

263

264

265

266

267

268

269

270

271

272

273

274

275

276

277

278

279

280

281

282

283

284

Figure S17. Simulation results for the benchmarked pipelines at an intermediate tree-

depth of 10.0 Myr for the single-split dataset.

Figure S18. Simulation results for the benchmarked pipelines at an intermediate tree-

depth of 15.0 Myr for the single-split dataset.

Figure S19. Simulation results for the benchmarked pipelines at a high tree-depth of

20.0 Myr for the single-split dataset.

Figure S20. Simulation results for the benchmarked pipelines at a high tree-depth of

Figure S23. Simulation results for the benchmarked pipelines at a shallow tree-depth

of 0.5 Myr for the double-split dataset.

Figure S21. Simulation results for the benchmarked pipelines at a very high tree-depth

of 40.0 Myr for the single-split dataset.

Figure S22. Simulation results for the benchmarked pipelines at a very high tree-depth

of 50.0 Myr for the single-split dataset.

30.0 Myr for the single-split dataset.

For Peer Review Only

Myr for the double-split dataset.

Myr for the double-split dataset.

Figure S26. Simulation results for the benchmarked pipelines at an intermediate tree-

depth of 3.0 Myr for the double-split dataset.

Figure S27. Simulation results for the benchmarked pipelines at an intermediate tree-

depth of 5.0 Myr for the double-split dataset.

Figure S28. Simulation results for the benchmarked pipelines at an intermediate tree-

depth of 7.0 Myr for the double-split dataset.

Figure S29. Simulation results for the benchmarked pipelines at an intermediate tree-

depth of 10.0 Myr for the double-split dataset.

http://mc.manuscriptcentral.com/systbiol

10

Figure S25. Simulation results for the benchmarked pipelines at a low tree-depth of 1.5

Figure S24. Simulation results for the benchmarked pipelines at a low tree-depth of 1.0

285

286

287

288

289

290

291

292

293

294

Systematic Biology

Page 80 of 79

Figure S30. Simulation results for the benchmarked pipelines at an intermediate tree-

depth of 15.0 Myr for the double-split dataset.

Figure S31. Simulation results for the benchmarked pipelines at a high tree-depth of

20.0 Myr for the double-split dataset.

Figure S32. Simulation results for the benchmarked pipelines at a high tree-depth of

30.0 Myr for the double-split dataset.

Figure S33. Simulation results for the benchmarked pipelines at a very high tree-depth

of 40.0 Myr for the double-split dataset.

Figure S34. Simulation results for the benchmarked pipelines at a very high tree-depth

of 50.0 Myr for the single-split dataset.

For Peer Review Only

http://mc.manuscriptcentral.com/systbiol

11


