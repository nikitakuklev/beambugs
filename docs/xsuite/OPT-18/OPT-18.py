"""OPT-18: Twiss transfer matrices omit reference-change amplitudes

Reconstructing a transfer matrix from a Twiss table with `get_R_matrix` or `get_R_matrix_table` omits the mode-amplitude factor whenever transverse phase-space volume changes, including across reference-momentum changes and under `radiation_method='full'` damping. Physical momentum conservation and directly tracked finite-difference matrices establish the expected transfer map. Rebasing 650.0 MeV/c protons to 1.170 GeV/c gives horizontal diagonal (1.342, 0.7454) and determinant 1 instead of (1, 0.5556) and 0.5556; a 5 MeV step gives +0.67% error in the horizontal position-to-momentum element R₁₂ (+11.8% over twenty steps), and a CLIC damping ring gives determinant 1.000 versus 0.8983 tracked. Direct tracked matrices and radiation-free, constant-reference lines agree with the analytic map.

The script compares both Twiss-table matrix APIs with the analytic reference-coordinate Jacobian and a directly tracked finite-difference matrix. It exercises both open Twiss modes, two standalone reference-change elements and a segment with internal reference changes, including simultaneous acceleration. Same-row maps, unchanged reference and a fixed-reference cavity gain are controls.
"""

from _prebuilt import identity, kernels, np
from _reference_momentum import cases, twiss, twiss_modes

identity()
failed = 0
for kind, ratio, _t, line, p, expected in cases():
    direct = line.get_R_matrix(particle_on_co=p, symmetrize=False)["R_matrix"]
    np.testing.assert_allclose(direct, expected, atol=3e-10, rtol=3e-10)
    for mode in twiss_modes(kind):
        tw = twiss(line, p, mode)
        matrix = tw.get_R_matrix(0, len(tw.name) - 1)
        table = tw.get_R_matrix_table().R_matrix[-1]
        np.testing.assert_allclose(matrix, table, atol=2e-14, rtol=2e-14)
        np.testing.assert_allclose(tw.get_R_matrix(0, 0), np.eye(6), atol=2e-14, rtol=2e-14)
        ok = np.allclose(matrix[:4, :4], expected[:4, :4], atol=3e-10, rtol=3e-10)
        if ratio == 1:
            np.testing.assert_allclose(matrix, expected, atol=3e-10, rtol=3e-10)
        elif not ok:
            # Each uncoupled transverse mode has its own removed amplitude.
            amplitudes = np.repeat([tw.nux[-1] / tw.nux[0], tw.nuy[-1] / tw.nuy[0]], 2)
            np.testing.assert_allclose(
                matrix[:4, :4] * amplitudes, expected[:4, :4], atol=3e-10, rtol=3e-10
            )
        failed += not ok
        print(
            f"{kind} a={ratio:g} mode={mode}: observed_diag=({matrix[0, 0]:.15g},{matrix[1, 1]:.15g}) expected_diag=({expected[0, 0]:.15g},{expected[1, 1]:.15g}) observed_det={np.linalg.det(matrix[:2, :2]):.15g} expected_det={1 / ratio:.15g} derivation=det(Rx)=Pold/Pnew physical_match={ok}"
        )
kernels()
print("DEFECT REPRODUCED" if failed else "NOT REPRODUCED")
