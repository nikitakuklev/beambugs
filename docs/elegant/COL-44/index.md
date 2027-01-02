---
title: "COL-44: An accelerating RFCW without a longitudinal wake evaluates its longitudinal space charge at the entrance momentum"
hide:
  - toc
---

# COL-44 — An accelerating RFCW without a longitudinal wake evaluates its longitudinal space charge at the entrance momentum

| | |
|---|---|
| Code | [Elegant](../index.md) · Collective effects |
| Priority | P1 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-11-04 on Elegant commit [`7514db3`](https://github.com/rtsoliday/elegant/commit/7514db36f764), committed 2026-11-04 |
| Status | **Fixed upstream**: not reproduced on 2027-01-01 with Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f) (head build) |
| Commit | [[gh:https://github.com/rtsoliday/elegant/commit/cbf3f37437e954f56e606ed283b5c4baaf1729ce]], fix, opened by others from this evidence |
| Source | [kick split, simple_rfca.c:552–559](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/simple_rfca.c#L552-L559)<br>[LSC call, simple_rfca.c:819–820](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/simple_rfca.c#L819-L820)<br>[impedance, lsc.c:625–628](https://github.com/rtsoliday/elegant/blob/0355dd6aca12c861971fbf8f3ae78a0ded991734/src/lsc.c#L625-L628)<br>[lsc.c:502](https://github.com/rtsoliday/elegant/blob/0355dd6aca12c861971fbf8f3ae78a0ded991734/src/lsc.c#L502)<br>[reference update, simple_rfca.c:1143–1144](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/simple_rfca.c#L1143-L1144)<br>[simple_rfca.c:1237](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/simple_rfca.c#L1237)<br>[1308](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/simple_rfca.c#L1308)<br>[wake.c:317–318](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/wake.c#L317-L318)<br>[RFCW manual, rfcw.tex:14–19](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/doc/rfcw.tex#L14-L19) |

An RFCW with LSC=1 computes every longitudinal space-charge kick with the beam momentum at the cavity entrance, whatever N_KICKS is, while the method the manual cites uses the local momentum. For an electron bunch of 160 μm rms length and 240 μm rms transverse size accelerated from Lorentz factor γ = 6 to 30 in one 0.8 m cavity, the energy kick at +1σ is 3.590 times the correct value. At high energy the factor is somewhat below the element's energy ratio: 1.611 for a 15 μm modulation accelerated from 135 to 250 MeV kinetic energy. One-kick RFCWs with CHANGE_P0=1, or a longitudinal wake (even all zero) with CHANGE_P0=1, give the correct kick within 0.35%.

Run `python COL-44.py` with [_elegant.py](../helpers/_elegant.py) and [_lsc.py](../helpers/_lsc.py) in the same directory.

??? example "Reproducer: COL-44.py"

    [Download COL-44.py](COL-44.py)

    ```python
    """COL-44: An accelerating RFCW without a longitudinal wake evaluates its longitudinal space charge at the entrance momentum

    An RFCW with LSC=1 computes every longitudinal space-charge kick with the beam momentum at the
    cavity entrance, whatever N_KICKS is, while the method the manual cites uses the local momentum.
    For an electron bunch of 160 μm rms length and 240 μm rms transverse size accelerated from Lorentz
    factor γ = 6 to 30 in one 0.8 m cavity, the energy kick at +1σ is 3.590 times the correct value. At
    high energy the factor is somewhat below the element's energy ratio: 1.611 for a 15 μm modulation
    accelerated from 135 to 250 MeV kinetic energy. One-kick RFCWs with CHANGE_P0=1, or a
    longitudinal wake (even all zero) with CHANGE_P0=1, give the correct kick within 0.35%.

    The script tracks 65536 electrons (Gaussian quantiles, sigma_ct = 160 um, rms sizes 240 um,
    1 fC) through a 0.8 m RFCW with FREQ=0 and PHASE=90, which accelerates every particle uniformly
    from gamma = 6 to 30, with LSC=1, 1024 LSC bins and 480 kicks, and through the same cavity split
    into 480 one-kick RFCWs with CHANGE_P0=1. It rebuilds both results in NumPy from Elegant's
    periodic LSC kick summed over the 480 kicks, once with the reference momentum at the entrance of
    the cavity that applies each kick and once with the beam momentum after each kick's RF gain, and
    requires each run to follow exactly one of the two. The verdict compares the single cavity with
    the same sum at the local momentum in the middle of each kick; the control runs the cavity with
    LSC=0.
    """

    import numpy as np
    from _elegant import verdict
    from _lsc import ME_EV, RADIUS_FACTOR, C, at, energy, periodic_kick, round_beam, track

    COUNT, SIGMA, SIGMA_R, CHARGE, BINS = 65536, 160e-6, 240e-6, 1e-15, 1024
    LENGTH, KICKS, GAMMA_IN, GAMMA_OUT = 0.8, 480, 6.0, 30.0
    RB = RADIUS_FACTOR * SIGMA_R
    VOLT = (GAMMA_OUT - GAMMA_IN) * ME_EV  # FREQ=0, PHASE=90: every kick adds VOLT/KICKS
    P_IN = float(np.sqrt(GAMMA_IN**2 - 1))
    RTOL = 1e-3  # rebuilt sums against Elegant; 1 fC makes the bunch's own redistribution negligible
    MIN_RATIO = 1.1  # defect if the single cavity exceeds the local-momentum sum by more than 10%

    BEAM = round_beam(COUNT, SIGMA, SIGMA_R, P_IN)
    Z = C * BEAM["t"]


    def cavity(segments: int, lsc: int) -> str:
        """`segments` equal RFCWs of KICKS/segments kicks each, together the 0.8 m cavity."""
        return (
            f"R: RFCW,L={LENGTH / segments!r},CELL_LENGTH={LENGTH / segments!r},"
            f"VOLT={VOLT / segments!r},FREQ=0,PHASE=90,CHANGE_P0=1,N_KICKS={KICKS // segments},"
            f"LSC={lsc},LSC_BINS={BINS},ZWAKE=0,TRWAKE=0"
        )


    def lsc_kick(segments: int, lsc: int = 1) -> np.ndarray:
        """Energy change (eV) of each particle beyond the common gain VOLT.

        The bunch is symmetric about z = 0 and the LSC kick antisymmetric, so pairing particle i
        with its mirror image removes the rounding of the 12 MeV gain.
        """
        out = track(
            f"Q: CHARGE,TOTAL={CHARGE!r}\n{cavity(segments, lsc)}",
            f"Q,{segments}*R",
            BEAM,
            P_IN,
        )
        gain = energy(out["p"]) - energy(P_IN) - VOLT
        return (gain - gain[::-1]) / 2


    def rebuilt(momenta: np.ndarray) -> np.ndarray:
        """Sum of Elegant's periodic LSC kick over the kicks, each of length LENGTH/KICKS, with the
        momentum in the impedance taken from `momenta` (one per kick). The bunch keeps its shape, so
        the momentum is the only input that differs between kicks."""
        total = np.zeros(COUNT)
        for p in np.unique(momenta):
            count = int(np.sum(momenta == p))
            total += count * periodic_kick(Z, float(p), RB, CHARGE, LENGTH / KICKS, BINS)[0]
        return total


    # Momentum at each kick. FREQ=0 makes gamma rise by (GAMMA_OUT - GAMMA_IN)/KICKS per kick, and
    # each RF kick precedes its LSC kick (simple_rfca.c: half drift, energy kick, LSC, half drift).
    # Two models of the momentum in the impedance:
    # - the reference momentum of the cavity that applies the kick: one cavity keeps the entrance
    #   momentum until CHANGE_P0 acts at the exit; in the split line kick k sees its cavity's entrance
    #   momentum, gamma = GAMMA_IN + k dgamma, set by the previous cavity's CHANGE_P0;
    # - the beam momentum after the kick's own RF gain, gamma = GAMMA_IN + (k + 1) dgamma, the same
    #   in both configurations.
    # Local physics: the impedance integrated along the cavity with the beam's momentum at each
    # point, here by the midpoint rule, gamma = GAMMA_IN + (k + 1/2) dgamma for kick k, whose error is
    # second order in dgamma. The after-gain model evaluates each kick at the end of its step, a
    # first-order error of about -0.34% here.
    step = (GAMMA_OUT - GAMMA_IN) / KICKS
    gamma = GAMMA_IN + step * np.arange(KICKS)  # at the entrance of kick k
    after = at(Z, rebuilt(np.sqrt((gamma + step) ** 2 - 1)), SIGMA)
    expected = at(Z, rebuilt(np.sqrt((gamma + step / 2) ** 2 - 1)), SIGMA)

    control = np.max(np.abs(lsc_kick(1, lsc=0)))
    print(f"serial one RFCW, LSC=0 (control): max |antisymmetric energy change| = {control:.3g} eV")
    if control > 1e-4:
        raise SystemExit("the cavity without LSC does not give every particle the same gain")

    defect = False
    for label, segments, entrance in (
        ("one RFCW, 480 kicks", 1, np.full(KICKS, P_IN)),
        ("480 one-kick RFCWs with CHANGE_P0=1", KICKS, np.sqrt(gamma**2 - 1)),
    ):
        observed = at(Z, lsc_kick(segments), SIGMA)
        models = {
            "cavity entrance momentum": at(Z, rebuilt(entrance), SIGMA),
            "beam momentum after each RF kick": after,
        }
        follows = [name for name, value in models.items() if abs(observed / value - 1) <= RTOL]
        print(
            f"serial {label}: LSC kick at +1 sigma observed={observed:.9g} eV "
            f"expected (local momentum)={expected:.9g} eV ratio={observed / expected:.6f}; "
            + ", ".join(f"rebuilt at the {name} {value:.9g} eV" for name, value in models.items())
            + f"; follows: {follows[0] if len(follows) == 1 else follows}"
        )
        if len(follows) != 1:
            raise SystemExit(f"{label}: Elegant follows {len(follows)} of the two rebuilt models")
        if segments == 1:
            defect = observed / expected > MIN_RATIO
    print(f"rebuild tolerance {RTOL:g} relative; defect if the one-cavity ratio exceeds {MIN_RATIO}")
    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-11-04</span> | master (`7514db36f764`), source with SDDS a3f730a14c49, CPU, serial |
| Confirmed<br><small class="bb-scope">accelerating RFCW</small> | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-04</span> | master (`7514db36f764`), source with SDDS a3f730a14c49, CPU, serial |

