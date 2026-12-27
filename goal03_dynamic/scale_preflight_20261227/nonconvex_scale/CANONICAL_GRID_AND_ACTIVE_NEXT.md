# Two full nonoverlapping residual time cells and next active derivative
Eight nonoverlapping width-.002 cells cover the .016 movie, with boundaries aligned to all observed slots. The previous narrow interval is replaced by wider certified cells and not added to them. Two cells complete:
* [.012,.014] strict physical contribution <=1.504738960e−7;
* [.014,.016] strict physical contribution <=1.370178668e−7.
Combined <=2.874917628e−7. The other six intervals are being evaluated sequentially; no full conditional error bound until all eight complete. The grid runner adds upward-padded 17-digit IEEE endpoints as exact rationals and uses outward exact integer square root and exact certified path-transfer factors.

For the active first-derivative conditional remainder, ACTIVE_CONDITIONAL_REMAINDER_GIRSANOV.md supplies the exact signed R1+R0 J identity. New rational degree11/13 path transfer grid, at .016 degree13 <=19.165; at .012 <=8.982. This does not evaluate the score product itself.
Exact stationary reference Gaussian b_c vector square norm=8572.68217657 (m=1.5), hence the martingale score component RMS at .016 is 8.2814; its input-mode histogram max fraction .24887. The drift-correction scalar Gaussian RMS 335.58 is a 512-sample diagnostic only. A generic unconditioned score RMS multiplication is not a valid bound and generic Hölder would be too expensive in precision; use signed joint contraction or a valid derivative-specific weighted estimate. No physical movie acquisition in this screen.
