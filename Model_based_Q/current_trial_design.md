# Handoff: Value-directed multicycle dose finding with recurrent DLTs

**Updated:** December 1, 2026  
**Project:** Bayesian Trial Design  
**Status:** Methodological proposal; no implementation or simulation validation yet.

This document supersedes the BOIN-based allocation proposal in `initial_proposal.md` where they differ. It consolidates the current discussion of within-trial dose allocation using constrained Q-values and risk–value frontiers. The present design uses a **fixed working logistic transition model**, not a known true model. Repeated model refitting during the trial is not part of this version. Final regimen recommendation and efficacy modeling are deliberately outside the current scope.

## 1. Scientific objective and agreed design requirements

The purpose is to direct each trial patient's treatment toward maximum expected future actual treatment delivery, subject to patient-specific and whole-course toxicity constraints. No DLT does not automatically imply escalation. Every permissible next dose is evaluated by considering its possible consequences over the remaining treatment horizon.

- Remove BOIN and use one model-based allocation framework.
- Use three ordered study dose levels, $L<M<H$.
- Allow recurrent DLTs after appropriate clinical recovery, with flexible maximum cycle count $K$ and DLT stopping threshold $m$ (typically $m\ll K$).
- Stop treatment at the $m$-th DLT. Permit adjacent dose movements, including staying; require de-escalation after a DLT when further treatment is clinically permissible.
- Force only the first cohort to start at L, subject to safety. Allow later cohorts to start adaptively at eligible doses.
- Use one constant next-cycle DLT probability threshold $\tau$ and an initial whole-course probability-risk budget $\epsilon=0.05$ for each patient.
- Maximize expected actual future drug delivery, without modeling efficacy for now.
- Do not impose monotone dose trajectories, a global ordering of sequence toxicity, or PAVA.

The mathematical framework is finite-horizon, chance-constrained model-based dynamic programming. It computes constrained Q-values from a transition model rather than estimating them by model-free Q-learning from sparse patient trajectories.

## 2. Design inputs and toxicity endpoint

| Input | Meaning | Illustrative value (not calibrated) |
|---|---|---|
| $K$ | Maximum number of cycles | 6 |
| $m$ | DLT count triggering discontinuation | 2 |
| $a(d)$ | Planned full amount for dose $d\in\{L,M,H\}$ | 10, 20, 30 mg |
| $x(d)$ | Scaled numerical dose covariate | Prespecified |
| $\epsilon$ | Initial course-risk budget | 0.05 |
| $\tau$ | Constant maximum next-DLT probability | 0.20 |
| $\lambda_Y,\lambda_D$ | Recency-decay factors | 0.5, 0.5 |
| $\hat\theta$ | Fixed working-model parameters | To be specified/calibrated |
| $c$ | Cohort size | 3 |
| $n_{\max}$ | Maximum number of patients | 30 |

For patient $i$ in cycle $j$, let $Y_{ij}\in\{0,1\}$ indicate a new DLT and define

$$
N_{ij}=\sum_{\ell=1}^{j}Y_{i\ell}.
$$

For a single patient, suppress the index $i$ and write $Y_j$ and $N_j$. Under stopping at the $m$-th DLT, the relevant count endpoint is $N_K\ge m$, not $N_K>m$. The latter is impossible for the observed stopped count (under the binary per-cycle event and no further counted events after stopping assumptions). Thus the model-based course-safety criterion is

$$
P_{\hat\theta}^{\pi}(N_K\ge m)\le\epsilon=0.05,
\qquad
P_{\hat\theta}^{\pi}(N_K<m)\ge1-\epsilon,
$$

where $\pi$ is the outcome-dependent dosing policy. If exactly $m$ DLTs are acceptable and the next is unacceptable, the stopping threshold must be changed to $m+1$. We use a non-strict boundary in this version; a strict inequality can instead be prespecified. Validate $1\le m\le K$ for the initial binary per-cycle model. A persistent DLT should not automatically become a new event in every cycle.

There are two distinct budgets:

- **DLT-count budget:** $m-r$, where $r=N_{j-1}$ is the observed prior DLT count. It decreases by one per new DLT.
- **Probability-risk budget:** $b_j\in[0,1]$, the allowable conditional probability of reaching $m$ DLTs under the remaining dosing policy. It is dynamically allocated and need not decrease along every realized patient history.

## 3. Fixed working logistic transition model

### 3.1 State and recency-weighted histories

Before cycle $j$ of a clinically eligible patient, define

$$
h_j=(j,r,d_{\mathrm{prev}},y_{\mathrm{prev}},R,C),
$$

where $r=N_{j-1}$, $d_{\mathrm{prev}}=d_{j-1}$, $y_{\mathrm{prev}}=Y_{j-1}$, and $R=R_j$, $C=C_j$ are

$$
R_j=\sum_{\ell<j}\lambda_Y^{j-1-\ell}Y_\ell,
\qquad
C_j=\sum_{\ell<j}\lambda_D^{j-1-\ell}x(d_\ell).
$$

Both history summaries are zero at enrollment. Fix the decay factors initially rather than estimate them from sparse trial data. For decay factors between zero and one, recent DLTs and doses have greater weight than distant events. The count $r$ remains in the decision state for stopping and budget feasibility, even though it is not a separate regression covariate.

### 3.2 True law versus working model

Distinguish the unknown true next-DLT probability $p_0(h,d)$ from our working-model prediction:

$$
p_{\hat\theta}(h,d)=P_{\hat\theta}(Y_j=1\mid h,d)
=\operatorname{logit}^{-1}\left\{\hat\alpha+\hat\beta x(d)+\hat\gamma R+\hat\eta C\right\}.
$$

Here $\hat\theta=(\hat\alpha,\hat\beta,\hat\gamma,\hat\eta)$ is a fixed parameter vector used for planning and allocation. The notation $\hat\theta$ does not presume the coefficients are accurately estimated, nor that the true outcome law is logistic or summarized adequately by $h$.

- $\hat\alpha$: baseline toxicity log-odds.
- $\hat\beta>0$: current-dose effect, monotone at fixed history for increasing $x(d)$.
- $\hat\gamma$: association of recent DLTs with subsequent toxicity; signed and regularized when fitted.
- $\hat\eta$: association of recent dose exposure with subsequent toxicity; signed and regularized to permit accumulation or tolerance.

There are four regression coefficients regardless of $K$ and $m$. Separate cycle effects, frailty, dose-by-history interactions and estimated decay parameters are excluded from the initial working model. These restrictions must be evaluated under misspecification.

**Current modeling convention:** supply a fixed $\hat\theta$ and calculate all hypothetical and actual planning probabilities from $p_{\hat\theta}$. Do not repeatedly refit the model during the trial. The source of the initial estimate (e.g., historical/pilot data or prior calibration) and whether any limited scheduled recalibration will ultimately be allowed remain unresolved. The present algorithm does not need those decisions to be made in order to define the frontier.

In simulation, generate outcomes from a separate true law $P_0$, and let the allocation algorithm use only $P_{\hat\theta}$. Correct-specification scenarios may set $P_0=P_{\hat\theta}$ as a benchmark, but that is not a design assumption.

### 3.3 State transition

After administering $d$ and observing $y\in\{0,1\}$, the initial binary-cycle transition is

$$
T(h,d,y)=(j+1,r+y,d,y,\lambda_YR+y,\lambda_DC+x(d)).
$$

Thus $h^0=T(h,d,0)$ and $h^1=T(h,d,1)$ are the two possible successor states. This recursion works without modification when $K$ or $m$ changes. The dose-history update above uses the assigned dose level; if partial administration materially affects future toxicity, the exposure summary should use actual administered amount, and the transition model may need to represent that amount as an additional outcome (see Section 5).

### 3.4 Optional later Bayesian extension (not part of current allocation)

A possible conditional likelihood for historical or pooled completed observations is

$$
L(\theta;D)=\prod_i\prod_{j\text{ observed}}
 p_\theta(h_{ij},d_{ij})^{Y_{ij}}
 \{1-p_\theta(h_{ij},d_{ij})\}^{1-Y_{ij}}.
$$

A Bayesian estimate could be used to obtain a fixed $\hat\theta$. This plug-in design is not the same as integrating posterior uncertainty. If a fixed posterior distribution rather than a point estimate is used for coherent joint predictions, its parameter draws may need conditional reweighting along hypothetical outcome branches; this is distinct from refitting after every real trial outcome. No such posterior-updating or uncertainty-integration mechanism is required or assumed for the current plug-in algorithm. No source of the initial fit or priors has yet been finalized.

## 4. Admissible dose actions

Use the coding $L=1$, $M=2$, $H=3$ only to express adjacency. Actual administered amounts, not ordinal labels, define the delivery reward.

| Previous dose | No DLT in previous cycle | DLT in previous cycle, after clinical recovery |
|---|---|---|
| L | L, M | No lower dose: stop or protocol-defined rescue |
| M | L, M, H | L |
| H | M, H | M |

**No automatic escalation after no DLT.** Every action in the appropriate row is evaluated; its Q-value and safety feasibility determine the decision. At $r\ge m$, discontinue regardless of previous dose. In the initial implementation a DLT at L triggers discontinuation; a temporary hold with later retreatment would require explicit additional transition rules.

Let $A(h)$ be the set of clinically permitted dosing actions, with the cycle-1 set supplied by the cohort-start rules. Define the next-cycle safety-filtered set

$$
A_{\mathrm{safe}}(h)=\{d\in A(h):p_{\hat\theta}(h,d)\le\tau\}.
$$

The same $\tau$ applies to all histories, cycles and doses. This filter is applied at every hypothetical and actual decision state. Course-risk feasibility is a separate restriction that depends on the continuation policy and probability budget.

An optional STOP action below $m$ is a working assumption, with zero further delivery and zero additional count-endpoint risk if no further counted toxicity occurs after stopping. This is not a finalized clinical management policy.

## 5. Objective: actual future treatment delivery

For a deterministic adaptive policy $\pi$, define model-implied conditional value and risk at state $h=h_j$:

$$
\widehat V(h,\pi)=E_{\hat\theta}^{\pi}\left[\sum_{\ell=j}^{K}A_\ell\mid h\right],
\qquad
\widehat R(h,\pi)=P_{\hat\theta}^{\pi}(N_K\ge m\mid h).
$$

Here $A_\ell$ denotes actual dose amount received in cycle $\ell$, zero after permanent discontinuation. This is a benefit surrogate, not demonstrated efficacy. The symbol $R$ in the state $h$ is the recency-weighted DLT history; $\widehat R(h,\pi)$ is the model-implied course risk. The hat and arguments distinguish these different quantities.

The conditional optimization is

$$
W(h,b)=\max_{\pi:\,\widehat R(h,\pi)\le b}\widehat V(h,\pi),
$$

where every policy satisfies the clinical action restrictions and the next-DLT threshold throughout. An infeasible state/budget pair has value $-\infty$. Only deterministic policies are considered initially; randomized mixtures may attain different risk–value trade-offs.

### 5.1 Do we need the full dose to be delivered before a DLT is recorded?

No. The temporal distinction is between dose assignment, actual administration, DLT occurrence, and DLT assessment. The assigned dose is chosen before the future DLT outcome is known, but a DLT may occur during administration, causing partial dosing or interruption. The fact that the binary outcome is assessed or recorded later does not mean the full planned dose was delivered first.

Define outcome-specific conditional expected current-cycle delivery:

$$
a_y(h,d)=E_{\hat\theta}[A_j\mid h,d,Y_j=y],\qquad y\in\{0,1\}.
$$

These quantities may be fixed by a clinically justified administration convention or specified by an additional delivery model. For a fully administered single-dose treatment, $a_0(h,d)=a_1(h,d)=a(d)$ may be appropriate. For a multiday or interruptible regimen, this equality may be unrealistic. We should not automatically assign the full amount $a(d)$ to a DLT-positive cycle.

Use the general outcome-specific reward in the frontier recursion. With $p=p_{\hat\theta}(h,d)$, the expected immediate reward is

$$
\bar a(h,d)=(1-p)a_0(h,d)+pa_1(h,d).
$$

If actual partial delivery also changes future toxicity, the binary-only successor state $T(h,d,y)$ must be extended to include actual exposure, potentially requiring additional branches or integration. The current two-branch formulation is exact for its working transition/reward model if the successor state is determined by $(h,d,y)$ and conditional mean current rewards are sufficient. The logistic DLT model alone does not identify partial-cycle delivery.

## 6. Risk–value frontier: backward calculation

The frontier $F(h)$ consists of nondominated model-implied pairs $(\widehat R,\widehat V)$ representing feasible deterministic future policies at $h$ (before imposing the probability budget). Each record stores the risk, value, current action and references to its two continuation policy records. A policy dominates another if it has no greater risk and no smaller value, with at least one strict inequality.

### 6.1 Terminal frontiers

$$
F(h)=
\begin{cases}
\{(1,0)\}, & r\ge m,\\
\{(0,0)\}, & j>K,\ r<m.
\end{cases}
$$

Below-threshold permanent stopping has the pair $(0,0)$ under the no-further-counted-DLT assumption. Check the threshold condition first, since a DLT in the final cycle can reach $m$. If delayed toxicities after stopping count toward the endpoint, the stop risk must be modeled rather than set to zero.

### 6.2 Combining successor frontiers

For each $d\in A_{\mathrm{safe}}(h)$, set $p=p_{\hat\theta}(h,d)$ and obtain $F(h^0)$ and $F(h^1)$. Consider every pair $u\in F(h^0)$ and $v\in F(h^1)$ with risks and values $(\widehat R_{0,u},\widehat V_{0,u})$ and $(\widehat R_{1,v},\widehat V_{1,v})$. Construct the policy that gives $d$ now, follows $u$ after no DLT and follows $v$ after DLT. Its risk and value are

$$
\widehat R_{uv}(d)=(1-p)\widehat R_{0,u}+p\widehat R_{1,v},
$$

$$
\widehat V_{uv}(d)=(1-p)\{a_0(h,d)+\widehat V_{0,u}\}
+p\{a_1(h,d)+\widehat V_{1,v}\}.
$$

When both branches deliver the full current dose, the value equation reduces to the earlier chat formulation

$$
\widehat V_{uv}(d)=a(d)+(1-p)\widehat V_{0,u}+p\widehat V_{1,v}.
$$

Pool the candidates across doses and STOP, then Pareto prune. Nonnegative branch weights make replacement of dominated continuations valid. The action-specific frontier $F_d(h)$ is the pruned set restricted to policies starting at $d$; $F(h)$ is the pruned union across actions.

**Why recursion is not circular:** each call advances the cycle by one, eventually reaching the terminal conditions. Calls generate future states forward in time; solved frontiers return backward from the end of the horizon. There is no hard-coded list of DLT patterns or cycle-specific formulas. The frontier construction does not require a budget argument; it retains the trade-offs for later budget filtering.

## 7. Constrained Q-values and dose decision

Define

$$
Q(h,b,d)=\max_{\substack{(\widehat R,\widehat V)\in F_d(h)\\\widehat R\le b}}\widehat V.
$$

Set $Q(h,b,d)=-\infty$ if no policy beginning with $d$ is feasible. Then

$$
d^*(h,b)=\arg\max_d Q(h,b,d),
$$

including STOP if allowed. For actual allocation, it is sufficient to select a policy of highest value from $F(h)$ satisfying $\widehat R\le b$. If dose-specific Q-values must be reported, retain $F_d(h)$ before globally pruning across doses. A suggested deterministic tie-break is lower risk and then lower current dose; a consistent residual tie-break is needed for exact duplicates.

Equivalently, the budgeted Bellman equation is

$$
Q(h,b,d)=\bar a(h,d)+\max_{b_0,b_1}\{(1-p)W(h^0,b_0)+pW(h^1,b_1)\},
$$

subject to $0\le b_0,b_1\le1$, feasible child continuations and

$$
(1-p)b_0+pb_1\le b.
$$

The frontier solves this optimization implicitly by choosing a pair of child continuation policies. No separate grid search over all possible branch budgets is required for the exact frontier approach.

## 8. Risk-budget allocation and forward execution

At enrollment, set $b_{1}=\epsilon=0.05$ for each patient. At cycle $j$, choose an optimal feasible policy $\pi^*$ with current dose $d^*$ and two child policies $\pi_0^*,\pi_1^*$. Write

$$
\widehat R_0^*=\widehat R(h^0,\pi_0^*),\qquad
\widehat R_1^*=\widehat R(h^1,\pi_1^*).
$$

The initial risk-budget allocation rule is

$$
b_{j+1}^{(0)}=\widehat R_0^*,\qquad
b_{j+1}^{(1)}=\widehat R_1^*.
$$

In the shorthand used in the chat, these are $b_0=\widehat R_0^*$ and $b_1=\widehat R_1^*$, where the subscripts refer to outcome branches, not cycles. The indexed form avoids confusing the DLT branch budget with the enrollment budget $b_1=\epsilon$.

Because the selected policy is feasible under the working model,

$$
(1-p_j)b_{j+1}^{(0)}+p_jb_{j+1}^{(1)}
=\widehat R(h_j,\pi^*)\le b_j,
\qquad p_j=p_{\hat\theta}(h_j,d^*).
$$

This equality of child budgets and child risks is a design choice, not an assumption that the true logistic law is known. It is sufficient for feasibility and optimal continuation under the same fixed working model. The algorithm calculates both potential budgets before administering the current dose, then the patient inherits only the budget corresponding to the observed outcome $y=Y_j$:

$$
h_{j+1}=T(h_j,d^*,y),\qquad b_{j+1}=b_{j+1}^{(y)}.
$$

We do not reset the budget to 0.05 in each cycle. With fixed $p_{\hat\theta}$ and unchanged constraints, one can compute an optimal policy at enrollment and follow the realized child pointers. Re-evaluating the frontier at the next state using the inherited budget is also model-optimal (up to ties); this is not model refitting. Patients' paths still adapt to their own observed DLTs.

### 8.1 Unused risk capacity

If the selected risk is less than the current budget, the slack is

$$
\Delta=b_j-\{(1-p_j)\widehat R_0^*+p_j\widehat R_1^*\}\ge0.
$$

More generally we can set $b_{j+1}^{(y)}=\widehat R_y^*+\delta_y$, with $\delta_y\ge0$, $b_{j+1}^{(y)}\le1$ and $(1-p_j)\delta_0+p_j\delta_1\le\Delta$. The current rule sets both increments to zero. No known true model is needed for this choice; slack allocation is an optional additional design decision, especially if the model or clinical constraints may later change. Under model misspecification, arbitrary slack is not a calibrated safety correction.

### 8.2 Model-implied course-risk guarantee

Under the working predictive law $P_{\hat\theta}$ and the specified management rules,

$$
E_{\hat\theta}(b_{j+1}\mid h_j,b_j)\le b_j.
$$

At a terminal state the budget covers the endpoint indicator: $I(N_K\ge m)\le b_{K+1}$. For early stops, extend the terminal budget unchanged through the common horizon, subject to the assumed no-further-counted-DLT rule. Iterated conditional expectation gives

$$
P_{\hat\theta}^{\pi}(N_K\ge m)\le E_{\hat\theta}^{\pi}(b_{K+1})\le b_1=\epsilon.
$$

**This is a working-model probability guarantee, not a guarantee under the unknown true law $P_0$.** For example, at a node where the true transition risk is $p_0$ rather than $p_j$, the difference in the true and model-based weighted child budgets is

$$
(p_0-p_j)\{b_{j+1}^{(1)}-b_{j+1}^{(0)}\}.
$$

Thus the local inequality need not hold under $P_0$. Misspecification may invalidate both next-DLT and course-level safety assessments; simulation and potentially uncertainty safeguards are needed. The 5% limit pertains to a patient's adaptive policy, not the probability that any patient in the entire trial reaches the endpoint, nor every conceivable fixed future dose sequence.

### 8.3 Special cases

- If $r=m-1$, the DLT branch is terminal with risk 1. Then $(1-p_j)b_{j+1}^{(0)}+p_j\le b_j$, so $p_j\le b_j$ is necessary in addition to $p_j\le\tau$.
- If fewer cycles remain than DLTs required to reach $m$, the count endpoint is impossible under the binary per-cycle assumption; the next-DLT limit still applies.
- A conditional branch budget may exceed 0.05 because the branch may be rare. The 5% course risk is an ex-ante outcome-weighted criterion; a universal conditional 5% limit would be a different, stronger requirement.

## 9. Compact implementation pseudocode

The following is language-independent pseudocode, not tested code. State transitions, admissible actions and the reward are defined mathematically above; they do not need to be rewritten for different $K,m$.

```text
FRONTIER(h, config, START_SET):
    if h.r >= m: return [(risk=1, value=0, action=STOP)]
    if h.j > K:  return [(risk=0, value=0, action=COMPLETE)]
    if cached:  return cached frontier

    candidates = [(risk=0, value=0, action=STOP)]  # working stop convention
    for d in clinically_allowed_actions(h, START_SET):
        p = fixed_working_probability(h, d)
        if p > tau: continue
        F0 = FRONTIER(T(h,d,0), config, START_SET)
        F1 = FRONTIER(T(h,d,1), config, START_SET)
        for u in F0:
            for v in F1:
                risk  = (1-p)*u.risk + p*v.risk
                value = (1-p)*(a_0(h,d)+u.value) + p*(a_1(h,d)+v.value)
                append (risk, value, action=d, child0=u, child1=v)
    frontier = Pareto_prune(candidates)
    cache and return frontier

ALLOCATE(h, b):
    select highest-value policy from FRONTIER(h) with risk <= b
    if selected action is STOP: discontinue
    otherwise administer selected dose and save both child risks
    after observing y: update h = T(h,d,y); inherit b = selected.child[y].risk
```

Pareto pruning sorts candidates by increasing risk and decreasing value for ties, retaining a candidate only when its value strictly exceeds all earlier retained values. Retain one representative of duplicates. The cache must distinguish the planning configuration (including the fixed model, horizon, threshold, clinical/reward rules and eligible starting-dose set) or be cleared when any of those changes. In particular, do not reuse an L-only first-cohort root frontier for a later cohort with additional permitted starts. Rounding recency summaries for cache reuse is an approximation, not exact memoization.

## 10. Cohort enrollment and adaptive initial doses

For each new patient, initialize $h_1=(1,0,\mathrm{NONE},0,0,0)$ and $b_1=\epsilon$. Only the first cohort is forced to start at L, and even that dose must pass safety checks; otherwise follow an accrual suspension/stopping rule. Later cohorts may start at M or H once eligible. A suggested (not finalized) opening rule is no skipping of unevaluated starting levels and at least three evaluable first-cycle observations at the immediately lower starting dose before opening the next higher starting dose. Later-cycle M exposures are not automatically evidence of first-cycle M safety because the histories differ.

All eligible starting doses use exactly the same frontier and Q-function as intrapatient decisions. Patients with identical histories, budgets and eligible actions receive the same deterministic assignment under the fixed model. Their paths diverge with their observed outcomes. Cohort information can affect starting-dose eligibility and safety management; with the working coefficients frozen, other patients' outcomes do **not** update the logistic risk predictions. Cross-patient statistical borrowing through a shared fitted model is possible when constructing the initial model or in a later explicitly specified update extension, not through a posterior refit in the current version.

At each treatment decision, check clinical eligibility, calculate/select the feasible policy, administer its current action, record actual delivered amount and observe the cycle outcome before determining the next state and inherited budget. Cohorts may overlap if permitted by the observation and accrual schedule. Recovery, late toxicity and the timing of DLT assessment need explicit protocol definitions.

## 11. Limitations and verification plan

1. **Unknown true toxicity law.** Test correct specification and alternative true mechanisms (long-memory carryover, tolerance, cycle trends, patient frailty, history interactions). Assess actual course-endpoint frequency and next-DLT risk under the true simulated law, not only the risk predicted by the working model.
2. **Initial model specification and sparse data.** Four coefficients do not guarantee estimability. Mandatory reductions, sparse recurrent-event states and informative survival complicate estimation of dose and DLT history effects. How to obtain and calibrate the frozen model remains an open issue.
3. **Computational growth.** The algorithm is generic in $K,m$, but the number of reachable histories and nondominated policies can grow substantially. Combining two frontiers costs up to $|F(h^0)|\times|F(h^1)|$ candidates per dose. Recency summaries limit exact state merging. Start with exact recursion, memoization and Pareto pruning; investigate conservative risk discretization or approximate pruning if needed.
4. **Discontinuation incentive.** Stopping early below $m$ can make an aggressive policy satisfy the recurrence-count constraint without being clinically desirable. Record completion, first and recurrent DLTs, reasons for stopping and actual dose delivered. Any additional completion or toxicity constraint needs clinical justification.
5. **Exploration versus exploitation.** Deterministic maximum-Q allocation with a frozen model is value-directed, not necessarily information-optimal. It does not learn from trial outcomes at the model-parameter level. Safety-filtered information-directed exploration or occasional model updates are distinct future extensions, not part of the present algorithm.
6. **Actual delivery model.** The protocol must specify whether doses are fully administered, interrupted or held, and how toxicity and partial exposure affect subsequent outcomes. Conditional mean rewards are insufficient if unrepresented actual exposure affects future risk. Clinical benefit is not necessarily monotone in total delivered dose; if H is safe and maximizes the defined objective, an optimal policy may repeatedly choose it.

Before extending the design, verify terminal cases ($m=1$, $r=m-1$, final-cycle DLT), all allowed movements (including staying), action-specific Q-values, child pointers, inherited budgets, and risk/value recursions. Compare the exact frontier with exhaustive deterministic-policy enumeration for small horizons. Under the working law, simulate the selected policy and check its empirical risk and value against predictions (allowing Monte Carlo error). Separately simulate under misspecified true laws and assess operating characteristics. Change inputs such as $(K,m)=(3,1),(6,2),(6,3),(8,2)$ without changing recursion logic; test cache isolation, numerical safety boundaries and computational scaling.

## 12. Literature context and current status

The earlier project discussion identified Fernandes et al. (2016), *Adaptive Phase I Clinical Trial Design Using Markov Models for Conditional Probability of Toxicity*, as a close precedent for conditional toxicity and expected dose delivery; Lee et al. (2015), *Bayesian Dose-Finding in Two Treatment Cycles Based on the Joint Utility of Efficacy and Toxicity*, as a precedent for multicycle patient-level Q-like optimization; Lyu et al. (2018), BaSyc, for cohort and within-patient adaptation; and Falke & Koopmeiners (2025) for carryover toxicity. This is a handoff of the design discussion, not a renewed literature review or a novelty claim.

**Agreed direction:** BOIN-free, flexible $K,m$, recency-weighted logistic predictor, adjacent choices including staying, mandatory de-escalation after DLT, constant next-DLT threshold, adaptive later cohort starts, actual future delivered-dose maximization, and a 0.05 initial course-risk budget. Use a fixed working model without assuming that it equals the true law or repeatedly refitting it during the trial.

**Working choices to test:** deterministic policies, binary new DLT per cycle, exact frontier pruning, optional early permanent stop below $m$, stop at L after DLT, no further counted toxicity after stopping, and child budgets equal to model-implied child risks without redistribution of slack. The full-dose reward is only a special case; the general formulation uses conditional actual-delivery rewards $a_y(h,d)$.

**Unresolved:** initial model source and calibration, clinical hyperparameters, actual-delivery and recovery/late-toxicity models, startup/opening rules, uncertainty safeguards, exploration strategy, and computational scalability. No implementation or simulation has yet been validated. Final regimen recommendation remains outside the present scope.
