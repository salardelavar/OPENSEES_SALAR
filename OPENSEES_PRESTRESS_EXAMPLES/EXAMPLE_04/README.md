# FINDING REQUIRED DEPTH OF A STRAIGHT-TENDON PRESTRESSED BEAM USING OPENSEESPY

# تعیین عمق مورد نیاز تیر پیش‌تنیده با تاندون مستقیم با استفاده از OpenSeesPy
OpenSeesPy Analysis and Iterative Sizing Procedure
--------------------------------------------------
This Python script determines the minimum required depth Hd of a simply
supported rectangular concrete beam that carries both self-weight and an
imposed uniform load while being prestressed by a straight tendon. The
governing criterion is that the extreme-fiber tensile stress under the
combined (prestress + external) moment must not exceed the modulus of
rupture fr = 0.7*sqrt(f'c). Because the self-weight moment depends on the
unknown depth, an iterative solution is performed: an initial guess of Hd
is supplied, OpenSeesPy builds a Timoshenko beam model, applies the
equivalent anchorage forces and end moments of the straight prestressing
tendon (no distributed tendon load, because y'' = 0) together with the total gravity load, extracts the peak absolute
moment, and updates the depth from the closed-form expression
Hd = sqrt(6*Mmax/(Bw*fr)) until convergence. Once the depth is known,
three load cases (prestress only, external load only, and the combination)
are re-analysed so that axial force, shear, moment and deflection diagrams
can be compared; a final stress check that includes the beneficial axial
compression from prestress is also reported.

Results Interpretation and Visualisation
----------------------------------------
The script prints the converged depth (rounded up to a practical 50 mm
increment), the residual of the design equation, mid-span camber, minimum
cover to the tendon, and the maximum tensile stress that actually occurs
when the prestressing force is taken into account. Five plots are
generated: a capacity-versus-demand curve that confirms the iterative
solution, the geometry of the beam and the straight tendon, and the
bending-moment, shear-force and deflection diagrams for the three load
cases. Together these outputs allow a designer to verify both the
serviceability limit state against cracking and the overall structural
response of the prestressed member.


![alt text](COVER_01.png)
![alt text](COVER_02.png)
