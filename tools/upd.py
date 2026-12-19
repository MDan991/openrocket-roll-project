import sys
def rep(path, pairs):
    s=open(path,encoding='utf-8').read()
    for a,b in pairs:
        assert s.count(a)==1,(path,a[:60],s.count(a))
        s=s.replace(a,b)
    open(path,'w',encoding='utf-8').write(s)
def addref(path, line, tag):
    s=open(path,encoding='utf-8').read()
    lines=s.split('\n'); i=lines.index('## References')
    j=i+1
    while not lines[j].startswith('- '): j+=1
    k=j
    while k<len(lines) and lines[k].startswith('- '):
        if lines[k][2:].lower()>line[2:].lower(): break
        k+=1
    lines.insert(k,line+tag)
    open(path,'w',encoding='utf-8').write('\n'.join(lines))
HW="- Hemsch, M. J., & Walker, E. L. (2011). The crucial role of error correlation for uncertainty modeling of CFD-based aerodynamics increments. *49th AIAA Aerospace Sciences Meeting*, Orlando, FL, AIAA 2011-173. https://doi.org/10.2514/6.2011-173"
m='methodology_summary_litreview.md'
rep(m,[
("It then uses the CFD to predict roll for larger (L1/L2) rockets, with stated uncertainty, following the framework of Roy and Oberkampf (2011).",
 "It also runs the CFD for larger (L1/L2) rockets as an exploratory section only: untested predictions with no accuracy claim, because no L1/L2 flight or wind-tunnel data exist."),
("""- **Scaling:** geometrically scaled fins are run at L1/L2 Reynolds and Mach numbers, so the extrapolation is in Re and Mach, not geometry.
- **Uncertainty band:** the model-scale CFD-vs-flight error, plus the Reynolds-sweep sensitivity, plus the GCI. This follows the validation-to-application extrapolation framework of Roy and Oberkampf (2011).
- **Status:** the results are presented as predictions, not validated results.""",
"""- **Status (decided 19 Dec 2026):** exploratory only. Geometrically scaled fins are run at L1/L2 Reynolds and Mach numbers. The CFD and OpenRocket predictions are reported side by side, with no uncertainty band and no accuracy claim.
- **Why no band:**
  - Roy and Oberkampf (2011) extrapolate model-form uncertainty from the validation domain with a regression and a prediction interval. The study's validation data span a narrow Reynolds range, and L1/L2 lies well outside it.
  - Hemsch and Walker (2011) use CFD only for the increment between Reynolds numbers. That requires strongly correlated CFD errors at the two conditions, which the study cannot measure.
- **What is reported instead:** how C_lδ, C_lp and their ratio vary across the B5 Reynolds sweep."""),
("- **[Decide]** L1/L2 in the main study or as an exploratory section.", "- **Decided (19 Dec 2026):** L1/L2 is an exploratory section."),
])
addref(m,HW,"")
c='cfd_literature_review.md'
rep(c,[
("- **Extrapolation.** Roy and Oberkampf (2011) [T] give a framework for verification, validation and uncertainty quantification in which model-form uncertainty assessed in a validation domain is extrapolated to an application domain. The study's L1/L2 predictions follow this framework.",
"""- **Extrapolation.**
  - Roy and Oberkampf (2011) [F, §4.5] fit a regression to the validation metric over the validation domain and add a statistical prediction interval at the application condition: model-form uncertainty = max(d̂, 0) + P. They state that this is separate from physics-based extrapolation, such as wind-tunnel to flight Reynolds number, and that it does not cover systems only distantly related to the tested ones.
  - Hemsch and Walker (2011) [F] used CFD only for the Reynolds-number increments from wind tunnel to flight (Ares I). The increment error is σ_Δ = √(2(1−ρ))·σ₁, so the increment is more reliable than the absolute CFD only if the errors at the two conditions are strongly correlated (ρ ≳ 0.8). Their code-to-code correlations were 0.63–0.85.
  - Because the study cannot measure that correlation, and its validation data span a narrow Reynolds range, its L1/L2 runs are reported as exploratory, with no uncertainty band."""),
("| L1/L2 as predictions with an uncertainty band | Roy & Oberkampf 2011 |",
 "| L1/L2 as exploratory predictions, with no uncertainty band | Roy & Oberkampf 2011; Hemsch & Walker 2011 (why a band is not supportable) |"),
("  - Oberkampf & Trucano 2002 and Roy & Oberkampf 2011 are cited for their framework from abstracts or record metadata and general knowledge; the specific points used should be checked against the full texts.",
 "  - Oberkampf & Trucano 2002 is cited for its framework from its abstract and general knowledge; the specific points used should be checked against the full text. Roy & Oberkampf 2011 §4.5 was read in full on 24 Nov 2026 (copy at ftp.demec.ufpr.br); the rest of that paper was not."),
("- Roy, C. J., & Oberkampf, W. L. (2011). A comprehensive framework for verification, validation, and uncertainty quantification in scientific computing. *Computer Methods in Applied Mechanics and Engineering*, 200(25–28), 2131–2144. https://doi.org/10.1016/j.cma.2011.03.016 [T]",
 "- Roy, C. J., & Oberkampf, W. L. (2011). A comprehensive framework for verification, validation, and uncertainty quantification in scientific computing. *Computer Methods in Applied Mechanics and Engineering*, 200(25–28), 2131–2144. https://doi.org/10.1016/j.cma.2011.03.016 [F, §4.5 only]"),
])
addref(c,HW," [F]")
print("ok")
