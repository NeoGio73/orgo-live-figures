@echo off
rem Chapter 4 calculations for orgo-live-figures. Double-click to run; each job is skipped once its .out says it finished.
set ORCA=F:\ORCA\orca.exe
cd /d "%~dp0"
findstr /c:"ORCA TERMINATED NORMALLY" "ring3.out" >nul 2>&1 && (echo ring3 already done) || (
  echo Running ring3 ...
  "%ORCA%" ring3.inp > ring3.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "ring3_cc.out" >nul 2>&1 && (echo ring3_cc already done) || (
  echo Running ring3_cc ...
  "%ORCA%" ring3_cc.inp > ring3_cc.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "ring4.out" >nul 2>&1 && (echo ring4 already done) || (
  echo Running ring4 ...
  "%ORCA%" ring4.inp > ring4.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "ring4_cc.out" >nul 2>&1 && (echo ring4_cc already done) || (
  echo Running ring4_cc ...
  "%ORCA%" ring4_cc.inp > ring4_cc.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "ring5.out" >nul 2>&1 && (echo ring5 already done) || (
  echo Running ring5 ...
  "%ORCA%" ring5.inp > ring5.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "ring5_cc.out" >nul 2>&1 && (echo ring5_cc already done) || (
  echo Running ring5_cc ...
  "%ORCA%" ring5_cc.inp > ring5_cc.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "F_eq.out" >nul 2>&1 && (echo F_eq already done) || (
  echo Running F_eq ...
  "%ORCA%" F_eq.inp > F_eq.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "F_eq_cc.out" >nul 2>&1 && (echo F_eq_cc already done) || (
  echo Running F_eq_cc ...
  "%ORCA%" F_eq_cc.inp > F_eq_cc.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "F_ax.out" >nul 2>&1 && (echo F_ax already done) || (
  echo Running F_ax ...
  "%ORCA%" F_ax.inp > F_ax.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "F_ax_cc.out" >nul 2>&1 && (echo F_ax_cc already done) || (
  echo Running F_ax_cc ...
  "%ORCA%" F_ax_cc.inp > F_ax_cc.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "Cl_eq.out" >nul 2>&1 && (echo Cl_eq already done) || (
  echo Running Cl_eq ...
  "%ORCA%" Cl_eq.inp > Cl_eq.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "Cl_eq_cc.out" >nul 2>&1 && (echo Cl_eq_cc already done) || (
  echo Running Cl_eq_cc ...
  "%ORCA%" Cl_eq_cc.inp > Cl_eq_cc.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "Cl_ax.out" >nul 2>&1 && (echo Cl_ax already done) || (
  echo Running Cl_ax ...
  "%ORCA%" Cl_ax.inp > Cl_ax.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "Cl_ax_cc.out" >nul 2>&1 && (echo Cl_ax_cc already done) || (
  echo Running Cl_ax_cc ...
  "%ORCA%" Cl_ax_cc.inp > Cl_ax_cc.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "Br_eq.out" >nul 2>&1 && (echo Br_eq already done) || (
  echo Running Br_eq ...
  "%ORCA%" Br_eq.inp > Br_eq.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "Br_eq_cc.out" >nul 2>&1 && (echo Br_eq_cc already done) || (
  echo Running Br_eq_cc ...
  "%ORCA%" Br_eq_cc.inp > Br_eq_cc.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "Br_ax.out" >nul 2>&1 && (echo Br_ax already done) || (
  echo Running Br_ax ...
  "%ORCA%" Br_ax.inp > Br_ax.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "Br_ax_cc.out" >nul 2>&1 && (echo Br_ax_cc already done) || (
  echo Running Br_ax_cc ...
  "%ORCA%" Br_ax_cc.inp > Br_ax_cc.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "ring6.out" >nul 2>&1 && (echo ring6 already done) || (
  echo Running ring6 ...
  "%ORCA%" ring6.inp > ring6.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "ring6_cc.out" >nul 2>&1 && (echo ring6_cc already done) || (
  echo Running ring6_cc ...
  "%ORCA%" ring6_cc.inp > ring6_cc.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "twistboat.out" >nul 2>&1 && (echo twistboat already done) || (
  echo Running twistboat ...
  "%ORCA%" twistboat.inp > twistboat.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "twistboat_cc.out" >nul 2>&1 && (echo twistboat_cc already done) || (
  echo Running twistboat_cc ...
  "%ORCA%" twistboat_cc.inp > twistboat_cc.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "OH_eq.out" >nul 2>&1 && (echo OH_eq already done) || (
  echo Running OH_eq ...
  "%ORCA%" OH_eq.inp > OH_eq.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "OH_eq_cc.out" >nul 2>&1 && (echo OH_eq_cc already done) || (
  echo Running OH_eq_cc ...
  "%ORCA%" OH_eq_cc.inp > OH_eq_cc.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "OH_ax.out" >nul 2>&1 && (echo OH_ax already done) || (
  echo Running OH_ax ...
  "%ORCA%" OH_ax.inp > OH_ax.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "OH_ax_cc.out" >nul 2>&1 && (echo OH_ax_cc already done) || (
  echo Running OH_ax_cc ...
  "%ORCA%" OH_ax_cc.inp > OH_ax_cc.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "CN_eq.out" >nul 2>&1 && (echo CN_eq already done) || (
  echo Running CN_eq ...
  "%ORCA%" CN_eq.inp > CN_eq.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "CN_eq_cc.out" >nul 2>&1 && (echo CN_eq_cc already done) || (
  echo Running CN_eq_cc ...
  "%ORCA%" CN_eq_cc.inp > CN_eq_cc.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "CN_ax.out" >nul 2>&1 && (echo CN_ax already done) || (
  echo Running CN_ax ...
  "%ORCA%" CN_ax.inp > CN_ax.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "CN_ax_cc.out" >nul 2>&1 && (echo CN_ax_cc already done) || (
  echo Running CN_ax_cc ...
  "%ORCA%" CN_ax_cc.inp > CN_ax_cc.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "hexane.out" >nul 2>&1 && (echo hexane already done) || (
  echo Running hexane ...
  "%ORCA%" hexane.inp > hexane.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "hexane_cc.out" >nul 2>&1 && (echo hexane_cc already done) || (
  echo Running hexane_cc ...
  "%ORCA%" hexane_cc.inp > hexane_cc.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "Me_eq.out" >nul 2>&1 && (echo Me_eq already done) || (
  echo Running Me_eq ...
  "%ORCA%" Me_eq.inp > Me_eq.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "Me_eq_cc.out" >nul 2>&1 && (echo Me_eq_cc already done) || (
  echo Running Me_eq_cc ...
  "%ORCA%" Me_eq_cc.inp > Me_eq_cc.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "Me_ax.out" >nul 2>&1 && (echo Me_ax already done) || (
  echo Running Me_ax ...
  "%ORCA%" Me_ax.inp > Me_ax.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "Me_ax_cc.out" >nul 2>&1 && (echo Me_ax_cc already done) || (
  echo Running Me_ax_cc ...
  "%ORCA%" Me_ax_cc.inp > Me_ax_cc.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "CO2H_eq.out" >nul 2>&1 && (echo CO2H_eq already done) || (
  echo Running CO2H_eq ...
  "%ORCA%" CO2H_eq.inp > CO2H_eq.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "CO2H_eq_cc.out" >nul 2>&1 && (echo CO2H_eq_cc already done) || (
  echo Running CO2H_eq_cc ...
  "%ORCA%" CO2H_eq_cc.inp > CO2H_eq_cc.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "CO2H_ax.out" >nul 2>&1 && (echo CO2H_ax already done) || (
  echo Running CO2H_ax ...
  "%ORCA%" CO2H_ax.inp > CO2H_ax.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "CO2H_ax_cc.out" >nul 2>&1 && (echo CO2H_ax_cc already done) || (
  echo Running CO2H_ax_cc ...
  "%ORCA%" CO2H_ax_cc.inp > CO2H_ax_cc.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "ring7.out" >nul 2>&1 && (echo ring7 already done) || (
  echo Running ring7 ...
  "%ORCA%" ring7.inp > ring7.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "ring7_cc.out" >nul 2>&1 && (echo ring7_cc already done) || (
  echo Running ring7_cc ...
  "%ORCA%" ring7_cc.inp > ring7_cc.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "heptane.out" >nul 2>&1 && (echo heptane already done) || (
  echo Running heptane ...
  "%ORCA%" heptane.inp > heptane.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "heptane_cc.out" >nul 2>&1 && (echo heptane_cc already done) || (
  echo Running heptane_cc ...
  "%ORCA%" heptane_cc.inp > heptane_cc.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "Et_eq.out" >nul 2>&1 && (echo Et_eq already done) || (
  echo Running Et_eq ...
  "%ORCA%" Et_eq.inp > Et_eq.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "Et_eq_cc.out" >nul 2>&1 && (echo Et_eq_cc already done) || (
  echo Running Et_eq_cc ...
  "%ORCA%" Et_eq_cc.inp > Et_eq_cc.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "Et_ax.out" >nul 2>&1 && (echo Et_ax already done) || (
  echo Running Et_ax ...
  "%ORCA%" Et_ax.inp > Et_ax.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "Et_ax_cc.out" >nul 2>&1 && (echo Et_ax_cc already done) || (
  echo Running Et_ax_cc ...
  "%ORCA%" Et_ax_cc.inp > Et_ax_cc.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "trans12_eqeq.out" >nul 2>&1 && (echo trans12_eqeq already done) || (
  echo Running trans12_eqeq ...
  "%ORCA%" trans12_eqeq.inp > trans12_eqeq.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "trans12_eqeq_cc.out" >nul 2>&1 && (echo trans12_eqeq_cc already done) || (
  echo Running trans12_eqeq_cc ...
  "%ORCA%" trans12_eqeq_cc.inp > trans12_eqeq_cc.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "trans12_axax.out" >nul 2>&1 && (echo trans12_axax already done) || (
  echo Running trans12_axax ...
  "%ORCA%" trans12_axax.inp > trans12_axax.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "trans12_axax_cc.out" >nul 2>&1 && (echo trans12_axax_cc already done) || (
  echo Running trans12_axax_cc ...
  "%ORCA%" trans12_axax_cc.inp > trans12_axax_cc.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "cis12_axeq.out" >nul 2>&1 && (echo cis12_axeq already done) || (
  echo Running cis12_axeq ...
  "%ORCA%" cis12_axeq.inp > cis12_axeq.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "cis12_axeq_cc.out" >nul 2>&1 && (echo cis12_axeq_cc already done) || (
  echo Running cis12_axeq_cc ...
  "%ORCA%" cis12_axeq_cc.inp > cis12_axeq_cc.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "cis12_eqax.out" >nul 2>&1 && (echo cis12_eqax already done) || (
  echo Running cis12_eqax ...
  "%ORCA%" cis12_eqax.inp > cis12_eqax.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "cis12_eqax_cc.out" >nul 2>&1 && (echo cis12_eqax_cc already done) || (
  echo Running cis12_eqax_cc ...
  "%ORCA%" cis12_eqax_cc.inp > cis12_eqax_cc.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "ring8.out" >nul 2>&1 && (echo ring8 already done) || (
  echo Running ring8 ...
  "%ORCA%" ring8.inp > ring8.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "ring8_cc.out" >nul 2>&1 && (echo ring8_cc already done) || (
  echo Running ring8_cc ...
  "%ORCA%" ring8_cc.inp > ring8_cc.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "octane.out" >nul 2>&1 && (echo octane already done) || (
  echo Running octane ...
  "%ORCA%" octane.inp > octane.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "octane_cc.out" >nul 2>&1 && (echo octane_cc already done) || (
  echo Running octane_cc ...
  "%ORCA%" octane_cc.inp > octane_cc.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "iPr_eq.out" >nul 2>&1 && (echo iPr_eq already done) || (
  echo Running iPr_eq ...
  "%ORCA%" iPr_eq.inp > iPr_eq.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "iPr_eq_cc.out" >nul 2>&1 && (echo iPr_eq_cc already done) || (
  echo Running iPr_eq_cc ...
  "%ORCA%" iPr_eq_cc.inp > iPr_eq_cc.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "iPr_ax.out" >nul 2>&1 && (echo iPr_ax already done) || (
  echo Running iPr_ax ...
  "%ORCA%" iPr_ax.inp > iPr_ax.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "iPr_ax_cc.out" >nul 2>&1 && (echo iPr_ax_cc already done) || (
  echo Running iPr_ax_cc ...
  "%ORCA%" iPr_ax_cc.inp > iPr_ax_cc.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "Ph_eq.out" >nul 2>&1 && (echo Ph_eq already done) || (
  echo Running Ph_eq ...
  "%ORCA%" Ph_eq.inp > Ph_eq.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "Ph_eq_cc.out" >nul 2>&1 && (echo Ph_eq_cc already done) || (
  echo Running Ph_eq_cc ...
  "%ORCA%" Ph_eq_cc.inp > Ph_eq_cc.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "Ph_ax.out" >nul 2>&1 && (echo Ph_ax already done) || (
  echo Running Ph_ax ...
  "%ORCA%" Ph_ax.inp > Ph_ax.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "Ph_ax_cc.out" >nul 2>&1 && (echo Ph_ax_cc already done) || (
  echo Running Ph_ax_cc ...
  "%ORCA%" Ph_ax_cc.inp > Ph_ax_cc.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "transdecalin_chairs.out" >nul 2>&1 && (echo transdecalin_chairs already done) || (
  echo Running transdecalin_chairs ...
  "%ORCA%" transdecalin_chairs.inp > transdecalin_chairs.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "transdecalin_chairs_cc.out" >nul 2>&1 && (echo transdecalin_chairs_cc already done) || (
  echo Running transdecalin_chairs_cc ...
  "%ORCA%" transdecalin_chairs_cc.inp > transdecalin_chairs_cc.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "cisdecalin_chairs.out" >nul 2>&1 && (echo cisdecalin_chairs already done) || (
  echo Running cisdecalin_chairs ...
  "%ORCA%" cisdecalin_chairs.inp > cisdecalin_chairs.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "cisdecalin_chairs_cc.out" >nul 2>&1 && (echo cisdecalin_chairs_cc already done) || (
  echo Running cisdecalin_chairs_cc ...
  "%ORCA%" cisdecalin_chairs_cc.inp > cisdecalin_chairs_cc.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "tBu_eq.out" >nul 2>&1 && (echo tBu_eq already done) || (
  echo Running tBu_eq ...
  "%ORCA%" tBu_eq.inp > tBu_eq.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "tBu_eq_cc.out" >nul 2>&1 && (echo tBu_eq_cc already done) || (
  echo Running tBu_eq_cc ...
  "%ORCA%" tBu_eq_cc.inp > tBu_eq_cc.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "tBu_ax.out" >nul 2>&1 && (echo tBu_ax already done) || (
  echo Running tBu_ax ...
  "%ORCA%" tBu_ax.inp > tBu_ax.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "tBu_ax_cc.out" >nul 2>&1 && (echo tBu_ax_cc already done) || (
  echo Running tBu_ax_cc ...
  "%ORCA%" tBu_ax_cc.inp > tBu_ax_cc.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "tBuCl_eqax.out" >nul 2>&1 && (echo tBuCl_eqax already done) || (
  echo Running tBuCl_eqax ...
  "%ORCA%" tBuCl_eqax.inp > tBuCl_eqax.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "tBuCl_eqax_cc.out" >nul 2>&1 && (echo tBuCl_eqax_cc already done) || (
  echo Running tBuCl_eqax_cc ...
  "%ORCA%" tBuCl_eqax_cc.inp > tBuCl_eqax_cc.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "tBuCl_axeq.out" >nul 2>&1 && (echo tBuCl_axeq already done) || (
  echo Running tBuCl_axeq ...
  "%ORCA%" tBuCl_axeq.inp > tBuCl_axeq.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "tBuCl_axeq_cc.out" >nul 2>&1 && (echo tBuCl_axeq_cc already done) || (
  echo Running tBuCl_axeq_cc ...
  "%ORCA%" tBuCl_axeq_cc.inp > tBuCl_axeq_cc.out
)
echo.
echo All Chapter 4 jobs have finished. Zip this whole folder and send it to Claude.
pause
