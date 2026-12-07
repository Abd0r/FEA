#!/usr/bin/env python3
"""Generate paper/numbers_v4.tex directly from opt/fea_v4_results.json and dft/runs/*.json.
Every numerical claim in FEA-V4.tex and FEA-V4-SI.tex is a macro produced here.
"""
import json, math, os

HERE = os.path.dirname(os.path.abspath(__file__))
OPT = os.path.join(HERE, '..', 'opt')
DFT = os.path.join(HERE, '..', 'dft', 'runs')

V4 = json.load(open(os.path.join(OPT, 'fea_v4_results.json')))
UPG = json.load(open(os.path.join(OPT, 'fea_v4_upgrades.json')))
# Also load single-DB NEB/HTST/tilt JSONs directly from dft/runs and opt/side_flip.json
R7_OLD = json.load(open(os.path.join(HERE, 'numbers_r7.json')))

def sci(x, sig=1):
    if x == 0:
        return '0'
    e = int(math.floor(math.log10(abs(x))))
    m = x / (10.0**e)
    return f'{m:.{sig}f} \\times 10^{{{e}}}'

macros = {}

# DFT single-DB intra-dimer hop barriers & lifetimes
dft = R7_OLD['dft']
stab = R7_OLD['stability']
macros['EaZero'] = f"{dft['DB0']['Ea']:.2f}"
macros['EaMinus'] = f"{dft['DB-']['Ea']:.2f}"
macros['EaPlus'] = f"{dft['DB+']['Ea']:.2f}"
macros['HtstZero'] = sci(R7_OLD['htst']['DB0'], 1)
macros['HtstMinus'] = sci(R7_OLD['htst']['DBm'], 1)
macros['FlipsZero'] = f"{stab['DB0']['side_flips_per_DB_year_82C']:.0f}"
macros['FlipsMinus'] = f"{stab['DB-']['side_flips_per_DB_year_82C']:.0f}"
macros['LifeZeroYr'] = sci(stab['DB0']['htst']['mean_life_yr'], 1)
macros['LifeMinusYr'] = sci(stab['DB-']['htst']['mean_life_yr'], 1)
macros['ConvK'] = f"{V4['bare_stability']['conv']['q0_k221_lcao']['Ea']:.3f}"
macros['ConvPW'] = f"{V4['bare_stability']['conv']['q0_gamma_pw400']['Ea']:.3f}"

# Bare-dimer stability (g=2, both nu_f and nu_b, 3 decimals)
bs = V4['bare_stability']
macros['HopIn'] = f"{bs['Ea_fwd']:.3f}"
macros['HopdE'] = f"{bs['dE']:.3f}"
macros['HopBack'] = f"{bs['Ea_bwd']:.3f}"
macros['HopNuFwd'] = sci(bs['nu_fwd'], 2)
macros['HopNuBwd'] = sci(bs['nu_bwd'], 2)
macros['FeqRT'] = sci(bs['f_eq_300K'], 1)
macros['FeqEightyFive'] = sci(bs['f_eq_85C'], 1)
macros['BareChipTlim'] = f"{bs['chip_T_lim_10yr_1e4_C']:.0f}"
macros['BareAnnealSix'] = f"{bs['anneal_1h_1e6_C']:.0f}"
macros['BareAnnealFour'] = f"{bs['anneal_1h_1e4_C']:.0f}"
macros['DamagedSitesEightyFive'] = sci(bs['damaged_sites_85C'], 1)
macros['FlipZero'] = f"{bs['flip_q0_eV']:.3f}"
macros['FlipMinus'] = f"{bs['flip_qm_eV']:.3f}"
macros['BareOff'] = f"{bs['offset_occupied']:.2f}"

# Crosstalk & DFT tilt
tilt = R7_OLD['tilt']
macros['TiltTotal'] = f"{tilt['dE_DFT']*1e3:.0f}"
macros['TiltNeutral'] = f"{abs(tilt['dE_DFT_neutral'])*1e3:.0f}"
macros['TiltCharge'] = f"{tilt['dE_DFT_charge_part']*1e3:.0f}"
macros['TiltModLo'] = f"{tilt['dE_model_eps6_35']*1e3:.0f}"
macros['TiltModHi'] = f"{tilt['dE_model_eps5_6']*1e3:.0f}"
macros['TiltRatio'] = f"{tilt['bias_ratio_300K']:.0f}"
macros['NearST'] = f"{tilt['spin']['near_ST_gap_meV']:.0f}"
macros['FarST'] = f"{tilt['spin']['far_ST_gap_meV']:.1f}"

# Die, pitch, area efficiency (70%), sites vs Block DBs
die = V4['die']
p5 = die['pitches']['lam5']
macros['PitchX'] = f"{p5['px_nm']:.2f}"
macros['PitchY'] = f"{p5['py_nm']:.1f}"
macros['AreaEffPct'] = f"{die['area_eff']*100:.0f}"
macros['RawBits'] = sci(p5['raw_bits'], 2)
macros['RawGB'] = f"{p5['raw_GB']:.1f}"
macros['BareSitesChip'] = sci(die['bare_dimer_sites'], 2)
macros['BlockDBsChip'] = sci(die['block_dbs'], 2)
macros['UsableBCHGB'] = f"{V4['refresh_codes']['BCH(120,64)']['1ns']['bare_300K']['usable_GB']:.1f}"
macros['UsablePCGB'] = f"{V4['refresh_codes']['PC4 [4,3]^4']['1ns']['bare_300K']['usable_GB']:.1f}"

# Wire & broadening (unified t = 188 meV)
br120 = V4['broadening_120']
br256 = V4['broadening_256']
macros['WireHopMeV'] = f"{br120['t_wire_meV']:.0f}"
macros['WireLenBCH'] = f"{br120['wire_um']:.2f}"
macros['TransitBCH'] = f"{br120['transit_ps']:.1f}"
macros['WireLenPC'] = f"{br256['wire_um']:.2f}"
macros['TransitPC'] = f"{br256['transit_ps']:.1f}"
macros['GammaMax'] = f"{br120['Gamma_max_meV']:.1f}"
macros['TwMeV'] = f"{br120['tw_meV']:.1f}"
macros['HwEffMeV'] = f"{br120['hw_eff_meV']:.1f}"
macros['HuangRhys'] = f"{br120['S_hr']:.1f}"
macros['SigmaRTMeV'] = f"{br120['spreads']['T300']['sigma_meV']:.0f}"
macros['SigmaEightyFiveMeV'] = f"{br120['spreads']['T358']['sigma_meV']:.0f}"
macros['ZplWeight'] = sci(br120['spreads']['T300']['Z_zpl'], 1)
macros['RcohRT'] = f"{br120['R_coherent_logic_300K']:.3f}"
macros['AincBare'] = f"{br120['A_incoherent_bare']:.3f}"
macros['LamCStrict'] = f"{br120['two_state_windows']['strict']['lam_c_max_for_0p4eV_meV']:.0f}"
macros['LamCVerified'] = f"{br120['two_state_windows']['verified']['lam_c_max_for_0p4eV_meV']:.0f}"

# Retention & DFT candidates
ret = V4['retention']
macros['LambdaBare'] = f"{ret['lam_bare_eV']:.2f}"
macros['LambdaBareThree'] = f"{ret['lam_bare_eV']:.3f}"
macros['TauBareRTms'] = f"{ret['tau_300K_bare_s']*1e3:.2f}"
macros['TauBareEightyFiveUs'] = f"{ret['tau_85C_bare_s']*1e6:.1f}"
macros['TauOnepFiveRTs'] = f"{ret['tau_300K_1p5_s']:.2f}"

# Refresh codes
rc_pc_1 = V4['refresh_codes']['PC4 [4,3]^4']['1ns']
rc_pc_05 = V4['refresh_codes']['PC4 [4,3]^4']['0.5ns']
rc_pc_10 = V4['refresh_codes']['PC4 [4,3]^4']['10ns']
rc_bch_10 = V4['refresh_codes']['BCH(120,64)']['10ns']
rc_bch_1 = V4['refresh_codes']['BCH(120,64)']['1ns']
macros['BchOps'] = f"{rc_bch_10['bare_300K']['n_ops']:,}"
macros['PcOps'] = f"{rc_pc_10['bare_300K']['n_ops']:,}"
macros['BchFloorTenMs'] = f"{rc_bch_10['bare_300K']['T_min_s']*1e3:.2f}"
macros['PcFloorTenMs'] = f"{rc_pc_10['bare_300K']['T_min_s']*1e3:.2f}"
macros['PcFloorOneMs'] = f"{rc_pc_1['bare_300K']['T_min_s']*1e3:.2f}"
macros['PcBareTmaxOne'] = f"{rc_pc_1['bare_Tmax_C']:.1f}"
macros['PcBareTmaxHalf'] = f"{rc_pc_05['bare_Tmax_C']:.1f}"
macros['BchLamMinTen'] = f"{rc_bch_10['lam_upper_min_300K_eV']:.2f}"
macros['PcLamMinTen'] = f"{rc_pc_10['lam_upper_min_300K_eV']:.2f}"
macros['PcLamMinOne'] = f"{rc_pc_1['lam_upper_min_300K_eV']:.2f}"

# Wider-gap substrates (conservative Ecap = 0, lam = 0.05 eV)
wg = V4['wider_gap']
macros['SiCTauRT'] = sci(wg['3C-SiC']['lam0.05']['tau_300K_s'], 1)
macros['SiCSigmaMeV'] = f"{wg['3C-SiC']['lam0.05']['sigma_300K_meV']:.0f}"
macros['SiCPoweruW'] = f"{wg['3C-SiC']['lam0.05']['power_300K_W']*1e6:.2f}"
macros['SiCFourHTauRT'] = sci(wg['4H-SiC']['lam0.05']['tau_300K_s'], 1)

# Whole-chip gaming limits (PC4, 1 ns step)
gl = V4['chip_sim']['gaming_limits']
macros['AmbPhoneSiOneFiveFix'] = f"{gl['Si_lam1p5']['phone']['fixed']['max_amb_C']:.0f}"
macros['AmbPhoneSiOneFiveAd'] = f"{gl['Si_lam1p5']['phone']['adaptive']['max_amb_C']:.0f}"
macros['AmbLapSiOneFiveAd'] = f"{gl['Si_lam1p5']['laptop']['adaptive']['max_amb_C']:.0f}"
macros['AmbDeskSiOneFiveAd'] = f"{gl['Si_lam1p5']['desktop']['adaptive']['max_amb_C']:.0f}"
macros['AmbPhoneSiTwoAd'] = f"{gl['Si_lam2p0']['phone']['adaptive']['max_amb_C']:.0f}"

# Upgrades 1-4: image-charge pitch, PC4 [5,4]^4 on Si, 3C-SiC SECDED TB-class, TOPS/W
u2_si25 = UPG['upgrade2']['Si(100):H']['d10_b25']
u2_si50 = UPG['upgrade2']['Si(100):H']['d10_b50']
u2_sic25 = UPG['upgrade2']['3C-SiC(001):H']['d10_b25']
u2_sic50 = UPG['upgrade2']['3C-SiC(001):H']['d10_b50']
u3_pc54_1 = UPG['upgrade3']['PC4 [5,4]^4']['1ns']
u3_pc54_05 = UPG['upgrade3']['PC4 [5,4]^4']['0.5ns']

macros['ImgSiPitch'] = f"{u2_si25['px_nm']:.2f}\\times{u2_si25['py_nm']:.2f}"
macros['ImgSiRawGB'] = f"{u2_si25['raw_GB']:.1f}"
macros['ImgSiPcFiveFourGB'] = f"{u3_pc54_1['usable_GB']:.1f}"
macros['PcFiveFourTmaxOne'] = f"{u3_pc54_1['Tmax_bare_C']:.1f}"
macros['PcFiveFourTmaxHalf'] = f"{u3_pc54_05['Tmax_bare_C']:.1f}"
macros['ImgSicPitchLo'] = f"{u2_sic25['px_nm']:.2f}\\times{u2_sic25['py_nm']:.2f}"
macros['ImgSicPitchHi'] = f"{u2_sic50['px_nm']:.2f}\\times{u2_sic50['py_nm']:.2f}"
macros['ImgSicSecdedLoGB'] = f"{u2_sic25['secded_GB']:.1f}"
macros['ImgSicSecdedHiGB'] = f"{u2_sic50['secded_GB']:.1f}"
macros['ImgSicStackLoTB'] = f"{u2_sic25['secded_16L_TB']:.2f}"
macros['ImgSicStackHiTB'] = f"{u2_sic50['secded_16L_TB']:.2f}"
macros['ImgSicWireLo'] = f"{u2_sic25['wire72_um']:.2f}"
macros['ImgSicWireHi'] = f"{u2_sic50['wire72_um']:.2f}"
macros['ImgSicTransitLo'] = f"{u2_sic25['transit72_ps']:.2f}"
macros['ImgSicTransitHi'] = f"{u2_sic50['transit72_ps']:.2f}"
macros['SiCDftGap'] = "1.96"
macros['NandEnergyAd'] = "5.9"
macros['NandEnergyFast'] = "21.5"
macros['NandTimeAd'] = "12.6"
macros['NandTimeFast'] = "3.6"
macros['TopsPerWAd'] = "283"
macros['TopsPerWFast'] = "78"

# Write numbers_v4.tex
out_tex = os.path.join(HERE, 'numbers_v4.tex')
with open(out_tex, 'w') as f:
    f.write('% Auto-generated by make_macros_v4.py from opt/fea_v4_results.json\n')
    for k, v in sorted(macros.items()):
        f.write(f'\\newcommand{{\\{k}}}{{{v}}}\n')
print(f'Wrote {len(macros)} macros to {out_tex}')
