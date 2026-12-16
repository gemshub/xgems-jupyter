# This example requires the pycte interface installed (pip install pycte==1.4.0 or newer)

Reactive transport involves the coupled movement of dissolved chemical species through porous media via advection and dispersion, alongside geochemical reactions such as mineral dissolution, precipitation, and aqueous speciation. These reactions continuously alter the chemical composition of the fluid and solid phases, while changes in fluid chemistry and mineralogy, in turn, influence subsequent transport and reaction processes.

The setting is a porous column of crushed calcite that receives a steady inflow of dilute magnesium chloride solution; because this water is undersaturated with respect to calcite, the mineral dissolves at the advancing front and releases calcium and carbonate into the pore water. Where those ions meet the incoming magnesium the water becomes supersaturated with dolomite, and the result is a short-lived dolomite band at the reaction front, which dissolves again once the local calcite is used up and fresh solution keeps arriving, so the dolomite zone migrates downstream with the calcite dissolution front.

# Files description:
- CalciteDolomite_GEMS.ipynb: Jupyter notebook containing the example;
- icNative.txt : file with the geometry and the initial conditions;
- hardcode_IC.py: Python script to prepare the icNative.txt;
- calcite_gems.dat: results from OpenGeoSys-GEM model (backup, if OGS file disappears).

# References

https://github.com/AnatoleLafond/PYCTE/tree/main

V. J. Azad, C. Li, C. Verba, J.H. Ideker, and O. Burkan Isgor (2016). A COMSOL–GEMS interface for modeling coupled reactive-transport geochemical processes. Computers & Geosciences, 92:79–89, July 2016. ISSN 0098-3004. doi:10.1016/j.cageo.2016.04.002. URL https://www.sciencedirect.com/science/article/pii/S0098300416300942.


G. Kosakowski and N. Watanabe (2014) OpenGeoSys-Gem: a numerical tool for calculating geochemical and porosity changes in saturated and partially saturated media Phys. Chem. Earth, Parts A/B/C, 70 (2014), pp. 138-149.

 
