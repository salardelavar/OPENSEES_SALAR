# HINGE-BY-HINGE AND NONLINEAR FIBER-SECTION ANALYSIS OF A PINNED-BASE STEEL PORTAL FRAME: STIFFNESS METHOD VS. OPENSEESPY VERIFICATION

# تحلیل مفصل‌به‌مفصل و تحلیل غیرخطی مقطع فایبری یک قاب خمشی فولادی با تکیه گاه مفصلی: صحت‌سنجی روش سختی با اوپنسیس

 This python script revisits the rectangular portal frame of Fig. 6.12 (Plastic Design and
 Second-Order Analysis of Steel Frames - W.F. Chen), a pinned-base frame loaded by a vertical
 load P at midspan and a horizontal load 0.4P at the left eaves, by replacing the book's
 mechanism-combination and dummy-load (virtual work) hand solution with two numerical
 approaches. The first is a hinge-by-hinge elastic-perfectly-plastic analysis built on the
 direct stiffness method, where each plastic hinge is modeled by releasing the corresponding
 member end through static condensation and the proportional load is incremented until the
 next critical section reaches its plastic moment Mp. This reproduces the hinge sequence
 (4, then 3), the collapse load Pc = 2.857Mp/L (2029 kN), the moment M2 = +0.143Mp at the
 left eaves, and the collapse deflections delta_3v = 0.263 and delta_4h = 0.523 (Mp*L^2/EI),
 matching the book's dummy-load results (Eqs. 6.7.12 and 6.7.13, last hinge at 3) of
 0.262 and 0.524. The second approach is a nonlinear OpenSeesPy model using force-based
 beam-column elements with a fiber-discretized 200 x 400 mm rectangular steel section and an
 elastic-perfectly-plastic material, driven by displacement control at point 3 under
 proportional loading to capture the complete load-deflection response. The OpenSees
 collapse load lies within about 0.5% of the theoretical value, and the final moment diagram
 (M2 = +0.142Mp, M3 = +1.003Mp, M4 = -1.005Mp) confirms the two-hinge collapse mechanism.
 The script also plots the load-deflection curves for the vertical deflection of point 3 and
 the horizontal deflection of point 4, together with the collapse moment diagrams of both
 methods, so it can serve as a verification benchmark that links classical plastic theory to
 nonlinear finite element practice, and it is easily adapted by changing the column height,
 span, load ratio, section dimensions, or material strength.

 An educational example for the basics of nonlinear static analysis and the concept of the plastic hinge.

![alt text](COVER.png)
