# -*- coding: utf-8 -*-
"""
output text file with preassigned values
Created on Tue Dec 15 15:54:40 2026

@author: urpi_l
"""

x0=0.01
xEnd=0.5
ndivs=100
dx=0.005
header=["%x","Ca(CO3)@","Ca(HCO3)+","Ca+2","CaOH+","Mg(CO3)@","Mg(HCO3)+","Mg+2","MgOH+","CO2@","CO3-2","HCO3-","CH4@","ClO4-","Cl-","H2@","O2@","OH-","H+","H2O@","CO2","CH4","H2","O2","Cal","Dis-Dol","Sn"]
vals=["5.54874375400605e-06","1.13330172658074e-07","0.0001169428238713","1.47503480470695e-07","2.55979223745952e-10","8.42245954404915e-12","9.47412372769573e-09","2.61474589014273e-10","2.24879015888069e-08","3.39066086158559e-05","8.31609664327159e-05","0","3.61299798628405e-32","2e-08","0","9.99999999947021e-05","8.31716417113331e-05","1.25835381552081e-10","55.5082900319043","0","0","0","0","0.000207","0","130.840729937927"]

h=''
for ii,hj in enumerate(header):
	  h=h+hj+"\t"
      
txt=h[:-1]	  
for i in range(0,ndivs):
	x=x0
	v=f'{(x+i*dx):.5f}'
	for ide,vj in enumerate(vals):
	  v=v+"\t"+str(vj)
	txt=txt+"\n"+v
with open("icNative.txt", "w") as file:
    file.write(txt)
