#!/usr/bin/python
#
#########################################################################
#
# Conversion of gczeta-cloudy.rb from ruby to python.
#
# Jordan Wels, Elon University
#
#########################################################################
#
# v1.0.10
#
# Tool to make GC abundance files from a master file and a list of zetas
# Master file includes fiducial abundances plus Xi and  breaks on
# an Fe scale.   Currently in GC_Masterv2.6.3.txt
#
# Input files can be Linear or Log zetas and in any base zeta scaling,
# selected in the first two lines followed by a simle list of zetas.
# See sample zeta_xxx.txt files.
#
# python ./gczeta-cloudy.py list
#
# eg
# python ./gczeta-cloudy.py zeta_linearFe.txt
#
########################################################################
#
# setup and init data

import sys
import math
import subprocess

el_symbol = ["H", "He", "Li", "Be", "B", 
             "C", "N", "O", "F", "Ne", 
             "Na", "Mg", "Al", "Si", "P", 
             "S", "Cl", "Ar", "K", "Ca", 
             "Sc", "Ti", "V", "Cr", "Mn", 
             "Fe", "Co", "Ni", "Cu", "Zn"]
el_num = {element: (index+1) for index, element in enumerate(el_symbol)}
el_name = {(index+1): element for index, element in enumerate(el_symbol)}

el_fullname = {
  1 : "Hydrogen",  2 :"Helium",  3 :"Lithium",  4 :"Beryllium",  5 :"Boron",
  6 : "Carbon",  7 : "Nitrogen",  8 : "Oxygen",  9 : "Fluorine", 10 : "Neon",
  11 : "Sodium", 12 : "Magnesium", 13 : "Aluminium", 14 : "Silicon", 15 : "Phosphorus" ,
  16 : "Sulphur", 17 : "Chlorine", 18 : "Argon", 19 : "Potassium", 20 : "Calcium",
  21 : "Scandium", 22 : "Titanium", 23 : "Vanadium", 24 : "Chromium", 25 : "Manganese",
  26 : "Iron", 27 : "Cobalt", 28 : "Nickel", 29 : "Copper", 30 : "Zinc" }

print()

xi  = [0] * len(el_symbol)
xi0 = [0] * len(el_symbol)
gc0 = [0] * len(el_symbol)

chi0 = -1.0
chi1 = +0.5
z_scale0 = "Fe"
#
z_list = sys.argv[1]
zeta_lines = []
with open(z_list, 'r') as z_lines:
    zeta_lines = [line.rstrip('\n') for line in z_lines]

zeta_type = "Linear"   # or Log in input file header

with open("GC_Masterv2.6.3.txt", 'r') as gc_lines:
    for index, line in enumerate(gc_lines):
        if index <= 4:
            print("", line.rstrip('\n'))
        if index == 2:
            separated = line.split()
            z_scale0 = separated[-1]

        if index == 3:
            separated = line.split()
            chi0 = float(separated[-1])

        if index == 4:
            separated = line.split()
            chi1 = float(separated[-1])

        if index > 5:
            separated = line.split()
            gc0[index - 6] = float(separated[2])
            el = int(separated[0])
            if el == 6 or el >= 8: # If not Nitrogen
                xi0[index-6] = float(separated[3])

he_slope = 10.0**(gc0[el_num["He"]-1]+1.0783)-1.0
print(f" He Slope: {he_slope}")

'''
 z_scale0 = element symbol for master file scale
 z_in_el  = element symbol for input file scale


 scale0_id   = base element idx of master file, usually Fe
 scale_in_id = base element idx of input file, usually Fe or O but may be any
 scaleO_id   = oxygen element idx for always haging zetaO for He

 zeta_in  = zeta value read in, log10 value always
 zeta_0   = zeta value in master file scale, usually Fe
 zeta_O   = zeta value in O scale always
'''

scale0_id  = el_num[z_scale0] - 1  # scale used in Master data file

########################################################################
#  Log or Linear zeta inputs

zeta_type = zeta_lines[0].split(' ')[1]
########################################################################
# chosen element scale in input file

z_in_el = zeta_lines[1].split(' ')[1]

scale_in_id = el_num[z_in_el] - 1  # 0 based for arrays
scaleO_id   = el_num["O"] - 1     # Oxygen scale independent of input
scaleFe_id  = el_num["Fe"] - 1    # Iron scale independent of input

# get master Xi for chosen input scale element
#
xi_in = xi0[scale_in_id]
print(f" Xi({z_in_el:<2})_{z_scale0:<2} = {xi_in}")
print()
print("   ========================")

# get scaled cuts from master => input scale
#
chi_lo  = chi0 + xi0[scale_in_id]
chi_hi  = chi_lo * ( chi1/chi0 )

print(f"      Chi_lo_{z_in_el:<2} = {chi_lo:6.3f}")
print(f"      Chi_hi_{z_in_el:<2} = {chi_hi:6.3f}")
print(f"      Xi({z_scale0:<2})_{z_in_el:<2} = {(xi0[scale0_id] - xi0[scale_in_id]):6.3f}")

print("   ========================")

specials = [1, 2, 3, 4, 5, 7] # H, He, Li, Be, B, N
for idx in range(len(el_symbol)):
    xi[idx] = xi0[idx] - xi_in
    if (idx+ 1) in specials:
        xi[idx] = 0.0

print()

########################################################################
#
# delta function for scale conversion and abundances offset
#
def delta_zxicc(z, x, id, c_lo, c_hi):
    delta = 0.0
    if z > c_hi:
        delta = (x[id]/c_lo) * c_hi
    elif z > c_lo:
        delta = (x[id]/c_lo)*z
    else:
        delta = x[id]
    return delta

########################################################################
#
# get zetas to evaluate and write to stdout

#
zeta_in   = 0.0  # from input file line
zeta_0    = 0.0  # in master file scale
zeta_O    = 0.0  # in oxygen scale
linzeta_O = 0.0

for index, l in enumerate(zeta_lines):
  
  if ( index > 1 ): #skipping first 2 lines
      ########################################################################
      #
      # read in zeta_in, also make zeta_0 (main GC data file scale) and
      # zeta_O for helium, independent of zeta_in scale.
      #
      # all zetas in dex unless otherwise noted
      #
      print()
      #
      #
      if (zeta_type == "Linear"):
        zeta_in = math.log10(float(l))  # read in a linear zeta, cvt to log
      else:
        zeta_in = float(l)  # read in a log zeta

      linzeta_in = 10.0**zeta_in

      ########################################################################
      # open an output abn file
      #
      file_prefix = f"GC_Z{z_in_el.strip()}_"
      file_name = "GCZ_XXX.abn"
      jfile_name = "GCZ_MXXX.json"
      if (zeta_type == "Linear"):
          file_id = int(round(linzeta_in*1000))
          file_name = f"{file_prefix}{file_id:04d}.abn"
          jfile_name = f"{file_prefix}{file_id:04d}.json"
      else:
          file_id = int(round(zeta_in*1000))
          if (file_id < 0):
              file_name = f"{file_prefix}M{-file_id:04d}.abn"
              jfile_name = f"{file_prefix}M{-file_id:04d}.json"
          else:
              file_name = f"{file_prefix}P{file_id:04d}.abn"
              jfile_name = f"{file_prefix}P{file_id:04d}.json"

      print(file_name)
      print(jfile_name)
    
      # create abund and JSON file at the same time
      with open(file_name, 'w') as f:
        with open(jfile_name, 'w') as fj:
          fj.write("{\n")

          f.write("#\n")
          f.write("# GC2016 Zeta-Delta Scaled abundance file\n")
          f.write("# Generated by gczeta-cloudy.py\n")
          date = subprocess.check_output("date", text=True)
          f.write(f"# Generated  :{date}")
          f.write("#\n")
          f.write("# Master File: GC_Masterv2.6.3.txt\n")
          f.write(f"# Master Base Element: {z_scale0}\n")
          f.write(f"#     Low Cut: {chi0:6.3f} dex\n")
          f.write(f"#    High Cut: {chi1:6.3f} dex\n")
          f.write("#\n")
          f.write(f"#   File Base Element: {z_in_el:<2}\n")
          f.write(f"#     Low Cut: {chi_lo:6.3f} dex\n")
          f.write(f"#    High Cut: {chi_hi:6.3f} dex\n")

          #
          ########################################################################
          #
          # make other zetas:
          #
          delta = delta_zxicc( zeta_in, xi, scale0_id, chi_lo, chi_hi )
          zeta_0 = delta + zeta_in # in master scale
          #
          delta = delta_zxicc( zeta_in, xi, scaleO_id, chi_lo, chi_hi )
          scaled_O  = gc0[scaleO_id] + delta + zeta_in
          zeta_O    = delta + zeta_in # oxygen scale
          #
          delta = delta_zxicc( zeta_in, xi, scaleFe_id, chi_lo, chi_hi )
          scaled_Fe  = gc0[scaleFe_id] + delta + zeta_in
          zeta_Fe   = delta + zeta_in # iron scale
          #
          linzeta_O = 10.0**zeta_O  # for helium scaling
          scaled_He = -1.0783 + math.log10(1.0 + he_slope * linzeta_O)

          f.write("# \n")
          f.write(f"# File abundance: log zeta_{el_name[scale_in_id+1]:<2} = {zeta_in:7.4f} dex\n")
          f.write(f"#               : linear zeta_{el_name[scale_in_id+1]:<2} = {linzeta_in:7.4f}\n")
          f.write("# \n")
          f.write("# Absolute Abundances:\n")
          f.write(f"#          log(He/H) = {scaled_He:7.4f} dex\n")
          f.write(f"#          log(O/H)  = {scaled_O:7.4f} dex\n")
          f.write(f"#          log(Fe/H) = {scaled_Fe:7.4f} dex\n")
          f.write("# \n")
          f.write(f"#       12+log(He/H) = {12.0 + scaled_He:7.4f} dex\n")
          f.write(f"#       12+log(O/H)  = {12.0 + scaled_O:7.4f} dex\n")
          f.write(f"#       12+log(Fe/H) = {12.0 + scaled_Fe:7.4f} dex\n")
          f.write("# \n")
          f.write(f"# GC2016 Fe :   log zeta_Fe = {zeta_Fe:7.4f} dex\n")
          f.write(f"# GC2016 O  :    log zeta_O = {zeta_O:7.4f} dex\n")
          f.write("# \n")
          f.write("# Comparison relative abundances at the same absolute abundances:\n")
          f.write("# \n")
          f.write(f"# AGSS09 Fe : AGSS09 [Fe/H] = {(zeta_Fe + (4.50-4.48)):7.4f} dex\n")
          f.write(f"# AG1989 Fe : AG1989 [Fe/H] = {(zeta_Fe + (4.33 - 4.48)):7.4f} dex\n")
          f.write("# \n")
          f.write(f"# AGSS09 O  : AGSS09  [O/H] = {(zeta_O + (3.31 - 3.24)):7.4f} dex\n")
          f.write(f"# AG1989 O  : AG1989  [O/H] = {(zeta_O + (3.07 - 3.24)):7.4f} dex\n")
          f.write("# \n")

          if (zeta_type == "Linear"):
            f.write(f"# GC2016 Zeta Scaled abundances, linear zeta_{el_name[scale_in_id+1]:<2} = {linzeta_in:7.4f}\n")
          else:
            f.write(f"# GC2016 Zeta Scaled  abundances, log zeta_{el_name[scale_in_id+1]:<2} = {zeta_in:7.4f}\n")

          f.write(f"# {len(el_name)} 1\n")

          print("========================================")
          print(f" log zeta_{z_scale0:<2}  log zeta_{z_in_el:<2}  log zeta_O ")
          print("========================================")
          print(f"   {zeta_0:9.6f}    {zeta_in:9.6f}   {zeta_O:9.6f}")
          
          ########################################################################
          #
          # now scale all the elements with zeta_in
          #
          print("========================================")
          print(" El  log[GC]   Xi(El)    Delta   logNew")
          print("========================================")

          #
          # create JSON file for website at the same time
          #


          for i in range(len(el_name)):
            
            delta = delta_zxicc( zeta_in, xi, i, chi_lo, chi_hi)
            gc_new = gc0[i] + delta + zeta_in

            # now special case some elements

            if (i+1 in specials):
                if i == 0: #Hydrogen = 0.0
                  gc_new = 0.0
                if i == (el_num["He"] - 1):
                  gc_new = scaled_He
                if i == (el_num["Li"] - 1):
                  gc_new = gc0[2]
                if i == (el_num["Be"] - 1):
                  gc_new = gc0[3]
                if i == (el_num["B"] - 1):
                  gc_new = gc0[4]
                if i == (el_num["N"] - 1):
                    delta = math.log10(10.0**(-0.764) + 10.0**(zeta_O-0.082))
                    gc_new = gc0[i] + delta + zeta_O
            if gc0[i] < -10.0:
                if gc_new < -10.0:
                  print(f" {el_name[i+1]:<2}   {gc0[i]:5.2f}  {xi[i]:7.4f}  {delta:7.4f}  {gc_new:6.3f}")
                else:
                  print(f" {el_name[i+1]:<2}   {gc0[i]:5.2f}  {xi[i]:7.4f}  {delta:7.4f}  {gc_new:7.4f}")
            else:
                if gc_new < -10:
                  print(f" {el_name[i+1]:<2}   {gc0[i]:6.3f}  {xi[i]:7.4f}  {delta:7.4f}  {gc_new:6.3f}")
                else:
                  print(f" {el_name[i+1]:<2}   {gc0[i]:6.3f}  {xi[i]:7.4f}  {delta:7.4f}  {gc_new:7.4f}")

            if gc_new < -10.0:
                f.write(f"{el_fullname[i+1]}  {10**gc_new:6.3E}\n")
                fj.write(f"\"{el_name[i+1]:<2}\":  {gc_new:6.3f},\n")
            else:
                f.write(f"{el_fullname[i+1]}  {10**gc_new:7.4E}\n")
                fj.write(f"\"{el_name[i+1]:<2}\":  {gc_new:7.4f},\n")
          print("========================================")
          fj.write("}\n")
print()
          
