#!/usr/bin/ruby
#
# v1.0.6
#
# Tool to make AG9189 abundance files from a master file and a list of zetas
# AG1989 special scaling has Xi = 0 for all elements, and fixes H and He,
# scales N wrt O with the primary/secondary fit and
# scales the rest by a simple scaling factor
#
# Input files can be Linear or Log zetas and in any base zeta scaling,
# selected in the first two lines followed by a simle list of zetas.
# See sample zeta_xxx.txt files.
#
# ./ag89zeta.rb list
#
# eg
# ./ag89zeta.rb zeta.txt
#
########################################################################
#
# setup and init data
#
ag_lines = File.readlines("AG89_Master.txt")
#
chi0 = -1.0
chi1 = +0.5
z_scale0 = "Fe"
#
z_list = ARGV[0]
zeta_lines = File.readlines("#{z_list}")
zeta_type = "Linear"   # or Log in input file header
#
n_elems = 30
el_num = {
  "H " => 1,  "He" => 2,  "Li" => 3,  "Be" => 4,   "B " => 5,
  "C " =>  6,  "N " => 7,  "O " => 8, "F " =>  9, "Ne" => 10,
  "Na" => 11, "Mg" => 12, "Al" => 13, "Si" => 14, "P " => 15,
  "S " => 16, "Cl" => 17, "Ar" => 18, "K " => 19, "Ca" => 20,
  "Sc" => 21, "Ti" => 22, "V " => 23, "Cr" => 24, "Mn" => 25,
  "Fe" => 26, "Co" => 27, "Ni" => 28, "Cu" => 29, "Zn" => 30 }
#
el_name = {
  1 => "H ",  2 => "He",  3 => "Li",  4 => "B ",  5 => "Be",
  6 => "C ",  7 => "N ",  8 => "O ",  9 => "F ", 10 => "Ne",
  11 => "Na", 12 => "Mg", 13 => "Al", 14 => "Si", 15 => "P " ,
  16 => "S ", 17 => "Cl", 18 => "Ar", 19 => "K ", 20 => "Ca",
  21 => "Sc", 22 => "Ti", 23 => "V ", 24 => "Cr", 25 => "Mn",
  26 => "Fe", 27 => "Co", 28 => "Ni", 29 => "Cu", 30 => "Zn"  }
#
# get breaks, Xi() and base abundances from master file
#
puts
#
xi  = Array.new(n_elems)
xi0 = Array.new(n_elems)
ag0 = Array.new(n_elems)
line_idx = 0
ag_lines.each do |l|
  line_idx += 1
  if line_idx <= 5
    puts " " << l
  end
  if line_idx == 3
    line = l.split(' ')
    z_scale0 = line[2]
    #    puts "#{z_scale0}"
  end
  if line_idx == 4
    line = l.split(' ')
    chi0 = Float(line[4])
    #    puts "#{chi0}"
  end
  if line_idx == 5
    line = l.split(' ')
    chi1 = Float(line[4])
    #    puts "#{chi1}"
  end
  if line_idx > 6
    line = l.split(' ')
    ag0[line_idx-7] = Float(line[2])
    el = Integer(line[0])
    xi0[line_idx-7] = 0.0
    if  el == 6
      xi0[line_idx-7] = Float(line[3])
    end
    if  el >= 8
      xi0[line_idx-7] = Float(line[3])
    end
  end
end
#
# z_scale0 = element symbol for master file scale
# z_in_el  = element symbol for input file scale
#
#
# scale0_id   = base element idx of master file, usually Fe
# scale_in_id = base element idx of input file, usually Fe or O but may be any
# scaleO_id   = oxygen element idx for always haging zetaO for He
#
# zeta_in  = zeta value read in, log10 value always
# zeta_0   = zeta value in master file scale, usually Fe
# zeta_O   = zeta value in O scale always
#
scale0_id  = el_num[z_scale0] - 1  # scale used in Master data file
#
########################################################################
#  Log or Linear zeta inputs
#
zeta_type = zeta_lines[0].split(' ')[1]
########################################################################
# chosen element scale in input file
#
z_in_el = zeta_lines[1].split(' ')[1]
if (z_in_el.length == 1) then
  z_in_el += " "
end
#
scale_in_id = el_num[z_in_el] - 1  # 0 based for arrays
scaleO_id   = el_num["O "] - 1     # Oxygen scale independent of input
scaleFe_id  = el_num["Fe"] - 1    # Iron scale independent of input
#
# get master Xi for chosen input scale element
#
xi_in   = xi0[scale_in_id]
puts " Xi(#{z_in_el})_#{z_scale0} = #{xi_in}"
puts
puts "   ========================"
#
# get scaled cuts from master => input scale
#
chi_lo  = chi0 + xi0[scale_in_id]
chi_hi  = chi_lo * ( chi1/chi0 )
#
puts "      Chi_lo_#{z_in_el} = " << format("%6.3f", chi_lo)
puts "      Chi_hi_#{z_in_el} = " << format("%6.3f", chi_hi)
puts "      Xi(#{z_scale0})_#{z_in_el} = " << format("%6.3f", xi0[scale0_id] - xi0[scale_in_id])
#
puts "   ========================"
#
# change xi to new base
#
specials = [1, 2, 7] # H, He, N
n_elems.times do |idx|
  xi[idx] = xi0[idx] - xi_in
  if specials.include?(idx+1) then
    xi[idx] = 0.0
  end
#  puts "      Xi(#{el_name[idx+1]})_#{z_in_el} = "<< format("%6.3f",xi[idx])
end
#
#puts "   ========================"
puts
########################################################################
#
# delta function for scale conversion and abundances offset
#
def delta_zxicc( z, x, id, c_lo, c_hi )
  del = 0.0
  if ( z > c_hi ) then
    del = ( x[ id ]/c_lo )*c_hi
  elsif ( z > c_lo ) then
    del = ( x[ id ]/c_lo )*z
  else
    del = x[ id ]
  end
  return del
end
#
########################################################################
#
# get zetas to evaluate and write to stdout
#
line_idx  = 0
#
zeta_in   = 0.0  # from input file line
zeta_0    = 0.0  # in master file scale
zeta_O    = 0.0  # in oxygen scale
#
zeta_lines.each do |l|
  #
  line_idx += 1
  if ( line_idx > 2 ) then # skip two line this time..
    ########################################################################
    #
    # read in zeta_in, also make zeta_0 (main GC data file scale) and
    # zeta_O for helium, independent of zeta_in scale.
    #
    # all zetas in dex unless otherwise noted
    #
    puts
    #
    #
    if (zeta_type == "Linear") then
      zeta_in = Math.log10(Float(l))  # read in a linear zeta, cvt to log
    else
      zeta_in = Float(l)  # read in a log zeta
    end
    ########################################################################
    # open an output abn file, special for N
    #
    file_name = "AG89S_PMXXXX.abn"
    file_id = Integer((zeta_in*1000).round)
    if (file_id < 0) then
      file_name = "AG89S_M" << format("%4.4d",-file_id) <<".abn"
    else
      file_name = "AG89S_P" << format("%4.4d",file_id) <<".abn"
    end
    puts file_name
    #
    File.open(file_name, 'w') do |f|
    #
    f.puts "\%"
    f.puts "\% AG89 special scaled abundance file"
    f.puts "\% Generated by ag89zeta v1.0.6"
    dt    = `date`
    f.puts "\% Generated  :#{dt}"
    f.puts "\%"
    f.puts "\% Master File: AG89_Master.txt"
    f.puts "\% Helium fraction constant, other metals scaled"
    f.puts "\% Except nitrogen, which has the N/O fit"
    #
    ########################################################################
    #
    # make other zetas:
    #
    delta = delta_zxicc( zeta_in, xi, scale0_id, chi_lo, chi_hi )
    zeta_0 = delta + zeta_in # in master scale
    #
    delta = delta_zxicc( zeta_in, xi, scaleO_id, chi_lo, chi_hi )
    zeta_O    = delta + zeta_in
    scaled_O  = ag0[scaleO_id] + delta + zeta_O # absolute O abund
    zeta_O_GC = zeta_O + (3.24 - 3.07)  # oxygen zeta in GC 2015 coordinates
    #
    delta = delta_zxicc( zeta_in, xi, scaleFe_id, chi_lo, chi_hi )
    zeta_Fe    = delta + zeta_in
    scaled_Fe  = ag0[scaleFe_id] + zeta_Fe
    zeta_Fe_GC = zeta_Fe + (4.48 - 4.33) # iron in GC 2015 coordinates
    #
    f.puts "\% "
    f.puts "\% File AG1989 relative abundance: [M/H] = " << format("%7.4f",zeta_in) <<" dex"
    f.puts "\% "
    f.puts "\% Absolute Abundances:"
    f.puts "\%          log(He/H) = " << format("%7.4f",ag0[el_num["He"]-1]) <<" dex"
    f.puts "\%          log(O/H)  = " << format("%7.4f",scaled_O) <<" dex"
    f.puts "\%          log(Fe/H) = " << format("%7.4f",scaled_Fe) <<" dex"
    f.puts "\% "
    f.puts "\%       12+log(He/H) = " << format("%7.4f",12.0+ag0[el_num["He"]-1]) <<" dex"
    f.puts "\%       12+log(O/H)  = " << format("%7.4f",12.0+scaled_O) <<" dex"
    f.puts "\%       12+log(Fe/H) = " << format("%7.4f",12.0+scaled_Fe) <<" dex"
    f.puts "\% "
    f.puts "\% Comparison relative abundances at the same absolute abundances:"
    f.puts "\% "
    f.puts "\% GC2015 Fe abundance:   log zeta_Fe = " << format("%7.4f",zeta_Fe_GC) <<" dex"
    f.puts "\% AGSS09 Fe abundance: AGSS09 [Fe/H] = " << format("%7.4f",zeta_Fe_GC + (4.50 - 4.48)) <<" dex"
    f.puts "\% "
    f.puts "\% GC2015 O  abundance:    log zeta_O = " << format("%7.4f",zeta_O_GC ) <<" dex"
    f.puts "\% AGSS09 O  abundance: AGSS09  [O/H] = " << format("%7.4f",zeta_O_GC  + (3.31 - 3.24)) <<" dex"
    f.puts "\% "
    f.puts " AG1989 special N scaled abundance, [M/H] = " << format("%7.4f",zeta_in) <<" dex"
    f.puts " #{n_elems} 1"
    #
    puts "========================================"
    puts " GClog zeta_Fe  log zeta_M  GClog zeta_O "
    puts "========================================"
    puts format("   %9.6f",zeta_Fe) << format("    %9.6f",zeta_in) << format("   %9.6f",zeta_O)
    ########################################################################
    #
    # now scale all the elements with zeta_in
    #
    puts "========================================"
    puts " El  log[GC]   Xi(El)    Delta   logNew"
    puts "========================================"
    n_elems.times do |i|
      #
      delta  = delta_zxicc( zeta_in, xi, i, chi_lo, chi_hi )
      ag_new = ag0[i] + delta + zeta_in  # input file scale
      #
      # now special case some elements
      #
      if specials.include?(i+1) then
        if (i == 0) then # Hydrogen = 0.0
          ag_new = 0.0
        end
        if (i == (el_num["He"]-1)) then # helium fixed
          ag_new = ag0[el_num["He"]-1]
        end
        if (i == (el_num["N "]-1)) then # Nitrogen scaling
          #gc_new = scaled_O +Math.log10(10.0**(-1.732) + 10.0**(2.19+scaled_O))
          delta = Math.log10(10.0**(-0.764) + 10.0**(zeta_O_GC - 0.082))
          ag_new = -4.21 + delta + zeta_O_GC
        end
      end
      #
      # write out, tidying up longer numbers when <= -10.000
      #
      if ( ag0[i] < -10.0) then
        if ( ag_new < -10.0) then
          puts " #{el_name[i+1]} "<< format("  %5.2f",ag0[i]) << format("  %7.4f",xi[i]) << format("  %7.4f",delta) << format("  %6.3f",ag_new)
        else
          puts " #{el_name[i+1]} "<< format("  %5.2f",ag0[i]) << format("  %7.4f",xi[i]) << format("  %7.4f",delta) << format("  %7.4f",ag_new)
        end
        else
        if ( ag_new < -10.0) then
          puts " #{el_name[i+1]} "<< format("  %6.3f",ag0[i]) << format("  %7.4f",xi[i]) << format("  %7.4f",delta) << format("  %6.3f",ag_new)
        else
          puts " #{el_name[i+1]} "<< format("  %6.3f",ag0[i]) << format("  %7.4f",xi[i]) << format("  %7.4f",delta) << format("  %7.4f",ag_new)
        end
        end
      #
      if ( ag_new < -10.0) then
        f.puts format(" %2d",(i+1)) << format("  %6.3f",ag_new)
      else
        f.puts format(" %2d",(i+1)) << format("  %7.4f",ag_new)
      end
      #
    end
    puts "========================================"
    end # output file

  end
end
puts


