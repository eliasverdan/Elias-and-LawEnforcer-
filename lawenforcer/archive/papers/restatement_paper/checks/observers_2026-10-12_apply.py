"""Apply the 12 October 2026 (later) edit to restatement.tex: the escape clause of Remark rem:observers made precise.

Remark rem:observers excluded a physical observer field by GW170817 "unless a symmetry enforces c_3 = -c_1". The
time-direction scoping note of 12 Oct (../spectral_route_2026-09/notes/time_direction_scoping_2026-10-12/NOTE.md,
section 3, refereed with Test TT) found that this escape is open but buys nothing the vacuum lacks:
  - with no other term, c_3 = -c_1 leaves Maxwell's kinetic term, which with the unit constraint is electrodynamics in
    a nonlinear gauge (Escobar-Urrutia), so its preferred frame is unobservable;
  - a physical frame needs c_3 = -c_1 imposed against the induced c_3 = 0 (a tuning to better than one part in 10^6)
    and a declared c_2 > c_1; the gravitational bounds then allow it at the lower end of the range, and at the upper
    end only with a further tuning c_2 ~ c_1 (Oost-Mukohyama-Wang);
  - in the cosmological background it supplies the polarisation again and nothing more: the complex structure needs a
    spatial axis, and an isotropic universe supplies none (Saadeh et al.).
Section 9 repeats the escape clause; it is updated to match. Two bibliography entries are added.

Every edit is an exact-anchor replacement that must match exactly once, on the committed text of ff5f001. The script
refuses to run on a file that has already been revised (it checks for the new bibitem SaadehIsotropy). It writes a
manifest with the SHA-256 of the file before and after and the list of edits.

Run from restatement_paper/checks/:
    python observers_2026-10-12_apply.py
"""
import hashlib
import json
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
TEX = HERE.parent / "restatement.tex"
MANIFEST = HERE / "observers_2026-10-12_manifest.json"

EDITS = [
    ("O1 rem:observers: the escape clause made precise",
     r"""scales between \(4\times10^{13}\) and \(2.4\times10^{15}\) GeV (A4), against the
bound \(|c_1+c_3|\lesssim10^{-15}\) from GW170817
\cite{GW170817,OostMukohyamaWang}, unless a symmetry enforces \(c_3=-c_1\).
\end{remark}""",
     r"""scales between \(4\times10^{13}\) and \(2.4\times10^{15}\) GeV (A4), against the
bound \(|c_1+c_3|\lesssim10^{-15}\) from GW170817
\cite{GW170817,OostMukohyamaWang}. The escape \(c_3=-c_1\) is open, but it buys
nothing the vacuum lacks.
\begin{itemize}
\item With no other term the kinetic term is Maxwell's. In flat space, with the unit
constraint and Gauss's law imposed initially, that is electrodynamics in a nonlinear
gauge to all orders in perturbation theory \cite{EscobarUrrutia}, so its preferred
frame is unobservable.
\item A physical frame needs \(c_3=-c_1\) imposed against the induced \(c_3=0\) (a
tuning to better than one part in \(10^6\) across that range) and a declared
\(c_2>c_1\). The gravitational bounds then allow it at the lower end of that range,
and at the upper end only with a further tuning \(c_2\approx c_1\)
\cite{OostMukohyamaWang}.
\item In the cosmological background it then supplies the polarisation again and
nothing more. The complex structure needs a spatial axis, and an isotropic universe
supplies none: the vector-mode anisotropy of the expansion is below
\(5\times10^{-11}\) of its rate \cite{SaadehIsotropy}.
\end{itemize}
\end{remark}"""),

    ("O2 Section 9: the escape clause as in rem:observers",
     r"""physical field it conflicts with the bound from GW170817 unless a symmetry enforces
\(c_3=-c_1\) (Remark~\ref{rem:observers}).""",
     r"""physical field it is excluded by GW170817 unless \(c_3=-c_1\) is imposed, and even
then, in an isotropic universe, it supplies only the polarisation again
(Remark~\ref{rem:observers})."""),

    ("O3 bibliography: EscobarUrrutia and SaadehIsotropy",
     r"""\bibitem{OostMukohyamaWang} J.~Oost, S.~Mukohyama, A.~Wang, \emph{Constraints on Einstein-aether theory after GW170817}, Phys.\ Rev.\ D 97 (2018) 124023, arXiv:1802.04303.
""",
     r"""\bibitem{OostMukohyamaWang} J.~Oost, S.~Mukohyama, A.~Wang, \emph{Constraints on Einstein-aether theory after GW170817}, Phys.\ Rev.\ D 97 (2018) 124023, arXiv:1802.04303.
\bibitem{EscobarUrrutia} C.~A.~Escobar, L.~F.~Urrutia, \emph{Photons emerging as Goldstone bosons from spontaneous Lorentz symmetry breaking: the Abelian Nambu model}, Phys.\ Rev.\ D 92 (2015) 025042, arXiv:1507.07801.
\bibitem{SaadehIsotropy} D.~Saadeh, S.~M.~Feeney, A.~Pontzen, H.~V.~Peiris, J.~D.~McEwen, \emph{How isotropic is the Universe?}, Phys.\ Rev.\ Lett.\ 117 (2016) 131302, arXiv:1605.07178.
"""),
]


def sha(b):
    return hashlib.sha256(b).hexdigest()


def main():
    raw = TEX.read_bytes()
    assert b"\r" not in raw, "restatement.tex is expected to be LF"
    text = raw.decode("utf-8")
    if r"\bibitem{SaadehIsotropy}" in text:
        raise SystemExit("already revised (SaadehIsotropy present); refusing to apply twice")
    before = sha(raw)
    log = []
    for name, old, new in EDITS:
        n = text.count(old)
        if n != 1:
            raise SystemExit(f"{name}: anchor found {n} times, expected 1")
        text = text.replace(old, new)
        log.append({"edit": name, "old_sha": sha(old.encode()), "new_sha": sha(new.encode())})
    out = text.encode("utf-8")
    TEX.write_bytes(out)
    MANIFEST.write_text(json.dumps({"file": "restatement_paper/restatement.tex", "before_sha256": before,
                                    "after_sha256": sha(out), "edits": log}, indent=1), encoding="utf-8")
    print(f"applied {len(log)} edits; before {before[:12]}, after {sha(out)[:12]}")


if __name__ == "__main__":
    main()
