

# Ancestral State Reconstruction (ASR) of Floral and Trophic Traits in Corallorhiza and Oreorchis

**Background Study**: Barrett, C.F., Freudenstein, J.V., Skibicki, S.V., Sinn, B.T., Chung, S.-W., Hsu, T.-C., Liao, W., Lee, S.Y., Luo, Y.-B., Yukawa, T., & Suetsugu, K. (2025). Phylogenomics and intergenomic conflict in a challenging orchid clade (Calypsoinae): monophyly of Corallorhiza, paraphyly of Oreorchis, and resurrection of Kitigorchis. Botanical Journal of the Linnean Society, boae092. https://doi.org/10.1093/botlinnean/boae092 

# 1. Discrete Characters in Phylogenetics

In comparative biology, discrete characters are traits that fall into distinct, countable categories (states) rather than varying along a continuous scale. Unlike continuous traits (such as leaf length or genome size), discrete traits are coded as integers, typically 0 and 1 for binary traits, or 0, 1, 2, etc., for multistate traits. In evolutionary studies, discrete characters are often used to represent presence/absence features, distinct morphological types, or ecological strategies across species on a phylogeny.

# 2. Model-Based Ancestral State Reconstruction

**Ancestral state reconstruction (ASR)** estimates the evolutionary history of a trait by inferring the most likely character states at internal nodes (ancestors) of a phylogenetic tree, given the observed states at the tips (extant species) and the branch lengths separating them.
Unlike parsimony—which simply minimizes the total number of evolutionary changes without accounting for branch lengths—model-based ASR (such as Maximum Likelihood and Bayesian stochastic character mapping, or SIMMAP) treats character evolution as a continuous-time Markov process. Under this framework:

Longer branches provide more evolutionary time—and therefore a higher probability—for a character state to change.

Rather than assigning a single rigid state to an ancestor, model-based methods estimate **posterior probabilities** (e.g., an 85% probability that an ancestor had state 0 and a 15% probability of state 1), capturing evolutionary uncertainty.

# 3. Models of Character State Evolution

When fitting a continuous-time Markov model to discrete data, we define a **transition rate matrix (Q)** that governs how fast states change into one another. Common models include:

**ER (Equal Rates)**: All possible transitions between states occur at the exact same rate (q0-1 = q1-0) This is the simplest model (1 parameter).

**SYM (Symmetrical)**: Forward and backward transitions between any pair of states occur at the same rate (qi-j = qj-i), though different pairs of states in a multistate character can have different rates. (Note: For a binary trait with only two states, SYM is identical to ER.)

**ARD (All-Rates-Different)**: Every possible transition has its own independent rate parameter (q0-1 > or < q1-0). For example, losing a complex structure might happen much faster than gaining it.

**Custom / Ordered Models**: Researchers can restrict specific transitions based on biological hypotheses—for instance, requiring a trait to pass through an intermediate state (0 -> 1 -> 2) rather than jumping directly (0 -> 2), or forbidding reversals.

We compare these competing models using **Akaike Information Criterion (AIC)** and AIC weights to identify which evolutionary scenario best explains the tip data without overfitting.

# 4. Transition Probabilities and Custom Constraints

The entries in the Q matrix specify instantaneous transition rates, which are combined with branch lengths (t) via matrix exponentiation (P = eQt) to calculate transition probabilities along every branch of the tree:

**Equal / Unweighted Rates**: Gains and losses are equally probable per unit of branch length.

**Weighted / Asymmetric Rates (ARD)**: One direction of evolution is favored over the other (e.g., high rate of trait loss, low rate of trait gain).

**No Reversals (Irreversible / Dollo-like Models)**: Certain transitions are set to 0 in the Q matrix. In our dataset, we test an irreversible "loss" model for trophic mode, reflecting the biological hypothesis that once a plant loses photosynthetic capacity and becomes fully dependent on fungi, regaining photosynthesis is highly unlikely.

# 5. Study System & Character States

In this tutorial, you will reconstruct four **floral morphology traits** and one **nutritional (trophic)** trait across 25 taxa of Corallorhiza (coralroot orchids) and Oreorchis from Barrett et al. (2025). 

This clade is an ideal system for ASR because it spans the evolutionary transition from green, photosynthetic orchids to leafless, non-photosynthetic parasites of fungi (mycoheterotrophs), accompanied by dramatic shifts in flower structure.

## Use the R code, tree file, and csv file with the traits" (on google drive):

Corza_oreorchis_asr_commands2.R

concat_h6_boot.contree

tiplabels2.csv

## Run the analyses, save your plots, and include them in your GitHub repository or wiki.


# The character state definitions are as follow (see Fig. 1): 

## Ltype: Labellum type

0 = Thin, flat (white, yellow, cream, or orange; typical of insect-pollinated flowers with a landing platform)

1 = Thick, boat-shaped (red, purple, or yellow and striped; characteristic of the Corallorhiza striata complex) 

##  lobe: Labellum lobes

0 = Absent (entire, unlobed lip)

1 = Present (lateral lobes present on the labellum, aiding pollinator positioning) 

## callus: Callus (fused lamellae at base of lip)

0 = Absent (smooth lip surface)

1 = Present (raised, fused ridges/lamellae on the lip that act as nectar guides or tactile cues for pollinators) 

## mentum: Mentum (nectar spur)

0 = Absent

1 = Present (a chin-like projection or spur formed by the column foot and lateral sepals, often associated with pollinator rewards) 

## troph: Trophic mode (multistate)

0 = Leafy / Autotrophic (AU) (possesses green leaves and relies primarily on photosynthesis)

1 = Partially mycoheterotrophic (PM) (retains some chlorophyll/photosynthesis, typically in stems/ovaries, while obtaining significant carbon from mycorrhizal fungi)

2 = Fully mycoheterotrophic (HM) (holomycotrophic; completely lacks functional photosynthesis and obtains 100% of its carbon from fungi)

<img width="800" height="500" alt="Characters" src="https://github.com/user-attachments/assets/2b2ac3f3-496d-48db-b657-5e1dc0e1d2b5" />

Fig. 1.

# Stochastic character mapping

**Stochastic character mapping** (often called simmapping) is a Bayesian method in evolutionary biology used to simulate and map probable histories of trait evolution (either discrete or continuous) across the branches of a phylogenetic tree. 

- Unlike traditional ancestral state reconstruction—which calculates the most likely state at specific nodes—stochastic mapping generates complete, plausible trajectories (or "simmaps") of when and where character states changed along tree edges.

- It samples possible evolutionary histories in proportion to their posterior probabilities under an explicit evolutionary model (such as continuous-time Markov chains for discrete traits or Brownian motion for continuous traits).

- Because a single map is just one of many possibilities, researchers typically generate hundreds or thousands of stochastic character maps in aggregate to account for uncertainty in phylogeny, branch lengths, and model parameters.



# Student Discussion Questions:

1.	For the four floral traits (ltype, lobe, callus, mentum), does ER or ARD receive higher AIC weight? What does that tell you about whether floral structures are gained and lost at similar rates?

2.	Looking at the stochastic character map for troph, how many independent times did full mycoheterotrophy (HM, state 2) evolve from partial mycoheterotrophy (PM, state 1) in Corallorhiza?

3.	What was the most likely trophic mode for the ancestor or Corallorhiza? What about the Corallorhiza striata and C. maculata species complexes?

4.	Can you think of a way that using this kind of ancestral reconstruction method might help you understand you own study system a bit better? How so?




### Useful citations 

Barrett, C. F., Freudenstein, J. V., Li, J., Mayfield-Jones, D. R., Perez, L., Pires, J. C., & Santos, C. (2014). Investigating the path of plastid genome degradation in an early-transitional clade of heterotrophic orchids, and implications for heterotrophic angiosperms. Molecular Biology and Evolution, 31(12), 3095-3112. https://doi.org/10.1093/molbev/msu252

Barrett, C. F., Freudenstein, J. V., Skibicki, S. V., Sinn, B. T., Chung, S.-W., Hsu, T.-C., Liao, W., Lee, S. Y., Luo, Y.-B., Yukawa, T., & Suetsugu, K. (2025). Phylogenomics and intergenomic conflict in a challenging orchid clade (Calypsoinae): monophyly of Corallorhiza, paraphyly of Oreorchis, and resurrection of Kitigorchis. Botanical Journal of the Linnean Society, boae092. https://doi.org/10.1093/botlinnean/boae092

Beaulieu, J. M., O'Meara, B. C., & Donoghue, M. J. (2013). Identifying hidden rate changes in the evolution of a binary morphological character: the evolution of plant habit in campanulid angiosperms. Systematic Biology, 62(5), 725-737. https://doi.org/10.1093/sysbio/syt034

Bollback, J. P. (2006). SIMMAP: Stochastic character mapping of discrete traits on phylogenies. BMC Bioinformatics, 7, 88. https://doi.org/10.1186/1471-2105-7-88

Burnham, K. P., & Anderson, D. R. (2002). Model selection and multimodel inference: A practical information-theoretic approach (2nd ed.). Springer.

Dollo, L. (1893). Les lois de l'évolution. Bulletin de la Société Belge de Géologie, de Paléontologie et d'Hydrologie, 7, 164-166.

Felsenstein, J. (2004). Inferring phylogenies. Sinauer Associates.

Freudenstein, J. V. (1997). A monograph of Corallorhiza (Orchidaceae). Harvard Papers in Botany, 1(10), 5-51.

Goldberg, E. E., & Igić, B. (2008). On phylogenetic tests of irreversible evolution. Evolution, 62(11), 2727-2741. [https://doi.org/10.1111/j.1558-5646.2008.00505.x](https://www.google.com/search?q=https://doi.org/10.1111/j.1558-5646.2008.00505.x)

Harmon, L. J. (2019). Phylogenetic comparative methods: Learning from trees. Open Textbook Library. https://lukejharmon.github.io/pcm/

Huelsenbeck, J. P., Nielsen, R., & Bollback, J. P. (2003). Stochastic mapping of morphological characters. Systematic Biology, 52(2), 131-158. [https://doi.org/10.1080/10635150390192780](https://www.google.com/search?q=https://doi.org/10.1080/10635150390192780)

Lewis, P. O. (2001). A likelihood approach to estimating phylogeny from discrete morphological character data. Systematic Biology, 50(6), 913-925. [https://doi.org/10.1080/106351501753462876](https://www.google.com/search?q=https://doi.org/10.1080/106351501753462876)

Merckx, V. S. F. T. (Ed.). (2013). Mycoheterotrophy: The biology of plants living on fungi. Springer. [https://doi.org/10.1007/978-1-4614-5209-6](https://www.google.com/search?q=https://doi.org/10.1007/978-1-4614-5209-6)

Nielsen, R. (2002). Mapping mutations on phylogenies. Systematic Biology, 51(5), 729-739. [https://doi.org/10.1080/10635150290102393](https://www.google.com/search?q=https://doi.org/10.1080/10635150290102393)

Pagel, M. (1994). Detecting correlated evolution on phylogenies: a general method for the comparative analysis of discrete characters. Proceedings of the Royal Society of London. Series B: Biological Sciences, 255(1342), 37-45. https://doi.org/10.1098/rspb.1994.0006

Pagel, M. (1999). The maximum likelihood approach to reconstructing ancestral character states of discrete characters on phylogenies. Systematic Biology, 48(3), 612-622. https://doi.org/10.1080/106351599260184

Paradis, E., & Schliep, K. (2019). ape 5.0: an environment for modern phylogenetics and evolutionary analyses in R. Bioinformatics, 35(3), 526-528. https://doi.org/10.1093/bioinformatics/bty633

Pearce, N., & Cribb, P. (1997). A revision of the genus Oreorchis (Orchidaceae). Edinburgh Journal of Botany, 54(3), 289-328. https://doi.org/10.1017/S0960428600004145

Pennell, M. W., Eastman, J. M., Slater, G. J., Brown, J. W., Uyeda, J. C., FitzJohn, R. G., Alfaro, M. E., & Harmon, L. J. (2014). geiger v2.0: an expanded suite of methods for fitting macroevolutionary models to phylogenetic trees. Bioinformatics, 30(15), 2216-2218. https://doi.org/10.1093/bioinformatics/btu181

R Core Team. (2025). R: A language and environment for statistical computing. R Foundation for Statistical Computing. https://www.r-project.org/

Revell, L. J. (2012). phytools: an R package for phylogenetic comparative biology (and other things). Methods in Ecology and Evolution, 3(2), 217-223. https://doi.org/10.1111/j.2041-210X.2011.00169.x

Revell, L. J. (2024). phytools 2.0: an updated R ecosystem for phylogenetic comparative methods (and other things). PeerJ, 12, e16505. [https://doi.org/10.7717/peerj.16505](https://www.google.com/search?q=https://doi.org/10.7717/peerj.16505)

Revell, L. J., & Harmon, L. J. (2022). Phylogenetic comparative methods in R. Princeton University Press.

Selosse, M.-A., & Roy, M. (2009). Green plants that feed on fungi: facts and questions about mixotrophy. Trends in Plant Science, 14(2), 64-70. https://doi.org/10.1016/j.tplants.2008.11.004