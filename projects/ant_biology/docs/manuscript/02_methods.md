# Methods

## Selection and unit of analysis

We used the first edition of the public ant biology reading list. This purposive collection grew from searches for examples of movement, social organization, construction and ecological interactions, alongside global syntheses. We retained a source link, a short attributed finding and a taxonomic label for each example. The selection has no prespecified sampling frame, exhaustive search log or independent duplicate screening. We therefore analyze the contents of a teaching collection and make no estimate of literature completeness.

A record represents a summarized finding. Each record in this edition has a distinct source URL. A family label groups broad evidence, including historical evidence from extinct ants. A genus label identifies a reference covering multiple species. A species label preserves the binomial used by the study. These labels describe how we indexed a source. A family label does not imply that the result holds for every member of Formicidae.

## Topic assignments and sensitivity checks

Each record received distinct terms from a 17-topic vocabulary. For instance, a study of route memory in *Lasius niger* links navigation, foraging and communication [@memory]. We counted each link once. Let $x_{it}$ equal one when record $i$ carries topic $t$ and zero otherwise. For a set of records $S$, @eq:coverage gives the number of records carrying each topic and the number of represented topics.

$$
c_t(S) = \sum_{i\in S} x_{it}, \qquad K(S) = \sum_t \mathbf{1}[c_t(S)>0].
$$ {#eq:coverage}

We also describe how assignments are distributed using Shannon entropy in bits [@shannon]. In @eq:entropy, the denominator counts topic assignments. A three-topic record contributes three assignments.

$$
p_t = \frac{c_t(S)}{\sum_u c_u(S)}, \qquad H(S) = -\sum_{t:p_t>0}p_t\log_2 p_t.
$$ {#eq:entropy}

We compared all records with the species subset and its complement. We then removed one record at a time from the full set and recomputed topic coverage without changing the remaining labels. This is a sensitivity check on editorial choices. The sources are not a random sample, so we do not attach sampling intervals to the differences.

## Implementation

MetaInformAnt reads the table, resolves parent themes through a local ontology, counts represented binomials, computes entropy and constructs a graph linking records to topics [@software]. We independently count the links from the table and compare the totals with the graph. We retain both the link list and the record IDs associated with topics lost in each deletion.
