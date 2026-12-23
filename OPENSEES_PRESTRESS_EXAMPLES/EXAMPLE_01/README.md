# EXACT-SLOPE EQUIVALENT-LOAD ANALYSIS OF A PARABOLICALLY PRESTRESSED CONCRETE BEAM USING OPENSEESPY

# تحلیل تیر بتنی پیش‌تنیده با کابل سهموی به روش بار معادل با شیب دقیق، با استفاده از اوپنسیس

 This Python script performs an exact-slope equivalent-load analysis of a simply supported,
 parabolically prestressed concrete beam using OpenSeesPy. It models a 10 m beam with a
 parabolic prestressing tendon (eccentricities eA = 0.20 m and eB = 0.60 m, midspan
 sag s = 1.2 m) subjected to a constant prestressing force P = 3000 kN. The code first
 defines the tendon geometry and its derivatives, then derives the exact equivalent
 distributed loads (wx horizontal and wy vertical) that the curved tendon exerts
 on the concrete, together with the concentrated anchorage forces and moments at the
 ends. Self-weight plus an imposed uniform load are combined into an external downward
 UDL. Three linear-elastic analyses are run with OpenSeesPy (200 beam-column elements):
 prestress alone, external UDL alone, and the combined case. Nodal forces from the
 equivalent loads are integrated with Gauss quadrature and applied as nodal loads;
 reactions, axial force, shear, moment, rotation and deflection diagrams are extracted 
 for each case.
 
 The results are printed for quick verification (mid-span moment and deflection checks
 against closed-form expressions) and visualised in two multi-panel figures. 
 The first figure shows the beam cross-section with the tendon profile, the
 equivalent vertical and horizontal distributed loads, the anchorage forces, and the
 support reactions. The second figure overlays the axial-force, shear, moment, rotation
 and deflection diagrams for the three load cases, making the beneficial effect of prestress
 (counteracting the external-load moment and reducing deflections) immediately apparent.
 All units are consistent (kN, m) and the analysis assumes constant prestress (no friction
 losses), linear-elastic concrete and small deflections.
 
 Assumes constant P (no friction/losses), linear elastic concrete, small deflections.

 ![alt text](COVER.png)
