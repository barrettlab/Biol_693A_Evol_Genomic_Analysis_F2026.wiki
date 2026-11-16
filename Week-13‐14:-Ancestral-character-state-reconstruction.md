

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



# Student Discussion Questions:

1.	For the four floral traits (ltype, lobe, callus, mentum), does ER or ARD receive higher AIC weight? What does that tell you about whether floral structures are gained and lost at similar rates?

2.	Looking at the stochastic character map for troph, how many independent times did full mycoheterotrophy (HM, state 2) evolve from partial mycoheterotrophy (PM, state 1) in Corallorhiza?

3.	What was the most likely trophic mode for the ancestor or Corallorhiza? What about the Corallorhiza striata and C. maculata species complexes?

4.	Can you think of a way that using this kind of ancestral reconstruction method might help you understand you own study system a bit better? How so?

