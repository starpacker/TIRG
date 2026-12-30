# Recomputed actual joint critical-slice Fisher certificate with entropy trace allocation

2026-12-30. Original fixed physical drive zero-external-field M1. No new physical integrations, data looks or collaborator work. Uses new exact weighted trace theorem ed69d443 and the unchanged stationary moment/score/radial certificate of 76dc6cc. **First gate still INCONCLUSIVE, Gate D OPEN.**

## Actual improved strict lower

For every original regular slow weighted critical q slice of positive asymptotic mass under the hypotheses of 272f6906 and ed69d443:
* tau>=-.234, **liminf Lambda>=.098**, improved from .095.
* If normalized marginal Fisher u->0 (as in actual regular TV scaling), **liminf D_force=V E Var(b_q|q) >= .030365913900927986**, improved from .028801594387332936.

The numerical force floor is an exact rational lower, 4802000000/158137838883. Use the decimal rounded DOWN .030365. The lower is necessary; no actual upper at all scales, critical existence or exclusion follows. The R4 fine held-out nominal risk .02793 lies below it, but R5 .03553 still above. Neither is an asymptotic population upper. No criterion relaxation.

## Rational reproduction

The JS implementation is a direct integer/rational port of joint_stronger.py at 76dc6cc; it uses the same actual signed mean/radial shared-residual inequalities and interval subdivision, same mean/R constraints and score cap, phi quartic/gamma etc. Only the score floor is strengthened by using the exact budget from ed69d443. On any hypothetical rectangle Lambda<=D, total normalized nonzero Fisher trace <=9*2.514+4.189*D+0.00001 eventually, the last positive guard pays actual trace transfer o(1). For each lower geometric cell select lower weight w=1 or kappa² and outward directional c. For lambda=.014 (J), .013 (g), use exact dual F(w,c,lambda)=w/c+lambda c if lambda*c²<=w, otherwise 2 sqrt(w lambda), with inward square roots and downward cell sum. Subtract lambda times that safe upper trace; take max with archived independent floors. Quotient and all interval operations exact BigInt reduced fractions, 1024 cells with the original radius guards. Choice of dual lambdas after exploratory deterministic arithmetic is immaterial to validity: every nonnegative lambda yields a lower bound, without looking at data. No model parameters or acceptance thresholds modified.

Exact result:
| test Lambda<= | certificate | nodes | gap approximate |
|---|---|---:|---:|
| .098 | excludes | 256 | +.000554599599979... |
| .099 | inconclusive | 246 | -.00003145065537... |
| .100 | inconclusive | 175 | -.0001496647498... |
Failures retained. In particular not claiming .099 or .100. Run node certify.js with no external dependencies; exact full fractions and residual rectangles are archived in RESULTS.json.

The force floor uses the original pointwise inequality Lambda²/K>=2 Lambda²/(Lambda+sqrt(Lambda²+Y/36)), with Y=EQ-z², and original signed radial score-projection upper on Y, not an invented bound. Recompute the archived floor.py logic at new Lambda lower .098 on [.098,.16] with width .0025 (last shortened bin). This uses independent original score floors, so it does not count the total-budget improvement twice. For Lambda>=.16 the true actual Q cap 8.125² gives simple monotone lower .0336049247>the reported minimum. Exact 25-bin minimum at [49/500,201/2000] with outward radical, final lower 4802000000/158137838883 and explicit limiting box included in results.

## Still unclosed

These stronger numbers are actual weighted critical-slice necessary restoring and hidden force floors with common score allocation, not an upper on D_force or a critical exponent. Need a true uniform actual bound on endogenous hidden feedback / genuine criticality. The largest unresolved debt remains actual low history mixing and the full same-critical-point camera exponent proof. No Gate D PASS.
