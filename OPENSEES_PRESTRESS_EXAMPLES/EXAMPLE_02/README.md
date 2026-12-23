# EXACT-SLOPE EQUIVALENT-LOAD ANALYSIS OF A V-PROFILE PRESTRESSED CONCRETE BEAM USING OPENSEESPY

# تحلیل تیر بتنی پیش‌تنیده با کابل V شکل به روش بار معادل با شیب دقیق، با استفاده از اوپنسیس

 
 This script is a linear-elastic, equivalent-load analysis of a 10 m simply supported
 midspan and carrying a constant 3000 kN. The exact tendon slopes are retained. The
 tendon becomes forces P cos θ and P sin θ with end moments Pe cos θ at the anchorages,
 and at the deviator an upward force of about 1397 kN, a horizontal force of 53 kN
 and the moment caused by its eccentricity. The straight tendon legs have no curvature
 and therefore apply no distributed load. The model uses 200 elastic beam-column
 elements. Self-weight plus 20 kN/m imposed load (57.5 kN/m in total) is applied as
 an element load. Prestress, external load and their combination are run separately,
 giving N, V, M, rotation and deflection, with statics checks on midspan moment and
 UDL deflection.

 Structurally, the prestress is self-equilibrated and produces no support reactions in
 this determinate beam. The primary moment is P y cos θ. Just left of midspan it is
 -2353 kNm, against +719 kNm from the external load, leaving a net hogging moment of
 -1635 kNm and about 0.27 mm of camber. With about 2942 kN of axial compression,
 gross-section theory gives about 0.22 MPa tension at the top and 4.14 MPa compression
 at the bottom. These are conceptual results, not a design: losses, creep, shrinkage,
 cracking and load factors are ignored, and with L/h = 3.3 the member is deep, so shear
 deformation and disturbed regions at the anchorages and deviator matter.

 Assumes constant P (no friction/losses), linear elastic concrete, small deflections.

 ![alt text](COVER.png)
