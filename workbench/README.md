# Six Adams search on the Figure 4a counts

The six explored a numerical question. How high could the mean control rate of one-sided expression be if the published totals were split differently between the two plants? The learner software had access to count combinations and a reward function. Source review, origin of the parent labels and interpretation of the biology were separate tasks.

## Five ways to search the same space

Each of 96 suites supplied two starting histories. Every condition used those same 192 histories, the same starting combination, and 32 proposals per member. The original study recorded 184,320 proposals across five conditions. These repeated searches reuse the same two plants.

| Condition | States per run, mean | Distinct states across runs | Reached maximum / 192 |
|---|---:|---:|---:|
| Shared Six Adams | 137.703 | 4,221 | 159 |
| Own archives, shared score | 136.562 | 4,353 | 158 |
| Random donors and moves | 135.208 | 3,827 | 172 |
| Private learner paths | 132.578 | 4,350 | 156 |
| Random private paths | 134.547 | 3,902 | 174 |

The shared learners had the highest mean coverage within a run. Random private paths reached the maximum most often. These are separate outcomes. Reaching a maximum in this search is a check against a known mathematical answer. It supplies no information about which allocation actually occurred.

## Design

Each path starts at `(0, 0, 1, 2, 38)`. The first two fields reverse the Tifrunner and YH parent assignments. The other fields are the original control counts assigned to Tifrunner for strongly paternal, strongly maternal and other results. YH receives the remainder. A move changes one coordinate by one or two transfers, by a random number of transfers, or by the maximum possible transfer. Two additional move types redraw all five coordinates.

Every new combination earns one point. A new high in the equal-weight control rate earns another. A missing control group has an undefined rate and ranks below every defined value. Label reversal changes the state identifier but leaves the direction-free rate unchanged.

| Code in the data | Starting point for a proposal | Choice of move | Credit |
|---|---|---|---|
| `shared` | Learner chooses an archive, then samples a least-used entry | Learned | Team |
| `one_board` | Least-used entry in own archive | Learned | Team |
| `shared_random` | Random archive, then a least-used entry | Random | Team |
| `solo` | Latest own combination | Learned | Individual |
| `uniform` | Latest own combination | Random | Individual |

The shared and private conditions differ in both access to history and how credit is assigned. The data do not isolate the contribution of cooperation alone.

## What the public check verifies

[team_sets.csv](team_sets.csv) holds one unordered set of distinct numerical outcomes per team run, including its start. Rows with the same pair index share a starting history across conditions. Consecutive pairs 0–1, 2–3 and so on belong to the same suite. The file contains no individual sequence of decisions or learned parameters.

Each ID is the zero-based row number in [allocations.csv](../results/allocations.csv), ignoring its header. Compute the ID as `(((2 * flip_T + flip_Y) * 4 + p_T) * 6 + m_T) * 78 + other_T`. A team hits the maximum when at least one ID has an equal-weight rate of 13/24. Four control splits attain the bound. Each split can carry four orientations, giving 16 qualifying IDs out of 7,488.

From the repository root, run `python3 -I -B recount.py`. The checker groups allocations by plant size and number of extreme results, recalculates the rates, checks the outcome IDs and recomputes [summary.csv](summary.csv). It counts distinct IDs per run, the union across runs and the number of runs reaching the maximum. All 960 sets include every parent orientation.

The private replay matched 14 stored output files across the five search conditions. This public package allows a recount of the numerical results from the team sets. It excludes training records, policy snapshots and move-by-move histories, so it cannot independently reproduce how the learners chose each proposal.
