
require 'atom.rb'
require 'colors.rb'
require 'fasta_iterator.rb'
require 'fasta_sequence.rb'
require 'jalview_annotation.rb'
require 'output_file.rb'
require 'parse_pdb.rb'
require 'residue.rb'

################################################################################
# Author::    	Darrell O. Ricke, Ph.D.  (mailto: doricke@gmail.com)
# Copyright:: 	Copyright (c) 2026 Darrell O. Ricke, Ph.D., Molecular BioInsights 
# License::   	GNU GPL license  (http://www.gnu.org/licenses/gpl.html)
# Contact::   	Molecular BioInsights, 37 Pilgrim Drive, Winchester, MA 01890
#
#             	This program is free software; you can redistribute it and/or modify
#             	it under the terms of the GNU General Public License as published by
#             	the Free Software Foundation; either version 2 of the License, or
#             	(at your option) any later version.
#         
#             	This program is distributed in the hope that it will be useful,
#             	but WITHOUT ANY WARRANTY; without even the implied warranty of
#             	MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#             	GNU General Public License for more details.
#
#               You should have received a copy of the GNU General Public License
#               along with this program. If not, see <http://www.gnu.org/licenses/>.
################################################################################

class MsaFlux

################################################################################

attr_accessor :max_len		# Maximum length observed

attr_accessor :mutations        # Disease mutations

attr_accessor :seqs		# Sequences

attr_accessor :severity         # Disease severity

attr_accessor :variation	# variation map

attr_accessor :variants         # Disease variants

################################################################################
AMINO = {"Ala" => "A", "Arg" => "R", "Asn" => "N", "Asp" => "D", "Cys" => "C",
         "Glu" => "E", "Gln" => "Q", "Gly" => "G", "His" => "H", "Ile" => "I",
         "Leu" => "L", "Lys" => "K", "Met" => "M", "Phe" => "F", "Pro" => "P",
         "Ser" => "S", "Thr" => "T", "Trp" => "W", "Tyr" => "Y", "Val" => "V",
         "Sto" => "*", "STO" => "*", "Ter" => "*", "TER" => "*", "Cgu" => "E",
         "CGU" => "E"}

# I/L/V, A/S, S/T, R/K, F/Y, D/E, E/Q, D/N, E/Q, N/Q
CONS_MASK = {'A' => 0x00002, 'B' => 0x00000, 'C' => 0x01000, 'D' => 0x00030,
             'E' => 0x00090, 'F' => 0x00008, 'G' => 0x02000, 'H' => 0x40000,
             'I' => 0x00001, 'J' => 0x00000, 'K' => 0x00100, 'L' => 0x00001,
             'M' => 0x00800, 'N' => 0x00060, 'O' => 0x00000, 'P' => 0x10000,
             'Q' => 0x000C0, 'R' => 0x00100, 'S' => 0x00006, 'T' => 0x00004,
             'U' => 0x00000, 'V' => 0x00001, 'W' => 0x20000, 'X' => 0xFFFFF,
             'Y' => 0x00008, 'Z' => 0x00000, '.' => 0xFFFFF, '-' => 0xFFFFF}

DISEASE = {"Severe" => "S", "Moderate" => "M", "Mild" => "m", "Not" => "N", 
           "severe" => "S", "moderate" => "M", "mild" => "m", "Not Reported" => "N",
           "Causative" => "C", "Neutral" => "N"}

################################################################################
# Add this protein sequence to the variation information.
def add_alignment( fasta )
  gene = get_gene( fasta )
  @variation[ gene ] = {} if @variation[ gene ].nil?
  for i in 0...fasta.sequence_data.size do
    aa = fasta.sequence_data[i]
    @variation[ gene ][ i ] = {} if @variation[ gene ][ i ].nil?
    if aa != '-' && aa != 'X' && aa != 'x' && aa != '.'
      @variation[ gene ][ i ][ aa ] = 0 if @variation[ gene ][ i ][ aa ].nil?
      @variation[ gene ][ i ][ aa ] += 1
    end  # if
  end  # for

  @max_len = fasta.sequence_data.size if fasta.sequence_data.size > @max_len
end  # add_alignment

################################################################################
# This method adds the MSA protein sequences to the variation summary map.
def add_seqs
  @variation = {}
  @seqs.each do |name, fasta|
    add_alignment( fasta )
  end  # do
end  # add_seqs

################################################################################
# Get the gene name.
def get_gene( fasta )
  gene = fasta.annotation[ "gene" ].upcase
  gene = fasta.annotation[ "EC" ] if gene.nil?
  gene = "X" if gene.nil?
  taxonomy = fasta.annotation[ "taxonomy" ]
  index = nil
  index = taxonomy.index( "Mammalia" ) if ! taxonomy.nil?
  gene += "+" if index.nil? && ! taxonomy.nil?
  return gene
end  # get_gene

################################################################################
# Get the organism name.
def get_organism( fasta )
  organism = fasta.annotation[ "organism" ]
  return organism
end  # get_organism

################################################################################
# Get the family name from the organism taxonomy list.
def get_subfamily( fasta )
  tax = fasta.annotation[ "taxonomy" ]
  parts = tax.split( "; " ) if ! tax.nil?
  return "" if parts.nil? || parts.size < 2

  names = {}
  parts.each do |name|
    names[name] = true
  end  # do
  return "Embecovirus" if names["Embecovirus"]
  return "Sarbecovirus" if names["Sarbecovirus"]
  return "Merbecovirus" if names["Merbecovirus"]
  return "Nobecovirus" if names["Nobecovirus"]
  return "Hibecovirus" if names["Hibecovirus"]
  return "Betacoronavirus" if names["Betacoronavirus"]
  return "Coronaviridae" if names["Coronaviridae"]

  return parts[-2]
end  # get_subfamily

################################################################################
# Get the family name from the organism taxonomy list.
def get_family( fasta )
  tax = fasta.annotation[ "taxonomy" ]
  parts = tax.split( "; " ) if ! tax.nil?
  return "" if parts.nil? || parts.size < 2
  return parts[-2]
end  # get_family

################################################################################
# This method reads in the FASTA sequences from the file.
def load_fastas( fasta_filename )
  @max_len = 0
  @fasta_name = fasta_filename
  in_fasta = FastaIterator.new( fasta_filename )
  in_fasta.open_file
  @seqs = in_fasta.read_fastas
  @seqs.each do |name, seq|
    seq.parse_annotation
    gene = seq.annotation[ "gene" ]
    organism = seq.annotation[ "organism" ]
  end  # do
  return @seqs
end  # method load_fastas

################################################################################
def record_severity( pos, disease_level )
  levels = disease_level.split( "/" )
  @severity = {} if @severity.nil?
  @severity[ pos ] = {} if @severity[ pos ].nil?
  levels.each do |level|
    @severity[ pos ][ DISEASE[ level ] ] = true
  end  # do
end  # record_severity

################################################################################
def load_mutations( gene_name, mutations_file )
  if gene_name == "F9"
    load_f9_mutations( mutations_file )
  else
    if (gene_name == "HBA1") || (gene_name == "HBB")
      load_hb_mutations( gene_name, mutations_file )
    else
      if gene_name == "TP53"
        load_p53_mutations( gene_name, mutations_file )
      else
        if (gene_name == "BRCA1") || (gene_name == "BRCA2")
          load_brca_mutations( gene_name, mutations_file )
        end  # if
      end  # if
    end  # if
  end  # if
end  # load_mutations

################################################################################
def load_brca_mutations( gene_name, mutations_file )
  @mutations = []
  mut_file = InputFile.new( mutations_file )
  mut_file.open_file()
  line = mut_file.next_line()  # header line
  while ( mut_file.is_end_of_file? == false )
    line = mut_file.next_line()
    if ( mut_file.is_end_of_file? == false )
       tokens = line.split( "\t" )
       protein = tokens[7]
       parts = protein.split( "(" )
       if (parts.size > 1) && (parts[1][-2] != "=")
         aa3 = parts[1][0..2]
         aa = AMINO[ aa3 ]
         pos = parts[1][3..-5].to_i
         mut3 = parts[1][-4..-2]
         mut = AMINO[ mut3 ]
         aa_pos_mut = "#{aa}#{pos}#{mut}"

         if ! aa.nil? && ! mut.nil? && mut != "*" 
           # Count the start codon as first alignment position
           record_severity( pos, "X" )
           @mutations << aa_pos_mut
         end  # if
       end  # if
    end  # if
  end  # while
end  # load_brca_mutations

################################################################################
def load_f9_mutations( mutations_file )
  @mutations = []
  mut_file = InputFile.new( mutations_file )
  mut_file.open_file()
  line = mut_file.next_line()  # header line
  while ( mut_file.is_end_of_file? == false )
    line = mut_file.next_line()
    if ( mut_file.is_end_of_file? == false )
       tokens = line.split
       aa_pos_mut = tokens[1]
       aa = aa_pos_mut[0]
       pos = aa_pos_mut[1...-1].to_i
       mut = aa_pos_mut[-1]
       @mutations << aa_pos_mut
       record_severity( pos, tokens[3] )
    end  # if
  end  # while
end  # load_f9_mutations

################################################################################
def load_hb_mutations( gene_name, mutations_file )
  @mutations = []
  mut_file = InputFile.new( mutations_file )
  mut_file.open_file()
  line = mut_file.next_line()  # header line
  while ( mut_file.is_end_of_file? == false )
    line = mut_file.next_line()
    if ( mut_file.is_end_of_file? == false )
       tokens = line.split( "\t" )
       hgvs_name = tokens[3]
       if hgvs_name[ 0..2 ] == gene_name[ 0..2 ]
         parts = tokens[1].split( "[" )
         if parts.size > 1
           common_name = tokens[1]
           aa = AMINO[ parts[1][0..2] ]
           mut = AMINO[ parts[1][4..6] ]
           if common_name[0..1] == "CD"
             pos = common_name[2..5].to_i
           else
             pos = 0 if common_name[0..6] == "Init CD"
           end  # if

           if ! aa.nil? && ! mut.nil? && mut != "*"
             # Count the start codon as first alignment position
             record_severity( pos+1, tokens[5] )
             aa_pos_mut = "#{aa}#{pos+1}#{mut}"
             @mutations << aa_pos_mut
            end  # if
          end  # if
       end  # if
    end  # if
  end  # while
end  # load_hb_mutations

################################################################################
def load_p53_mutations( gene_name, mutations_file )
  @mutations = []
  mut_file = InputFile.new( mutations_file )
  mut_file.open_file()
  line = mut_file.next_line()  # header line
  while ( mut_file.is_end_of_file? == false )
    line = mut_file.next_line()
    if ( mut_file.is_end_of_file? == false )
       tokens = line.split( "\t" )
       aa_pos_mut = tokens[38][2..-1]
       aa = aa_pos_mut[0]
       mut = aa_pos_mut[-1]
       del_index = aa_pos_mut.index( "del" )
       ins_index = aa_pos_mut.index( "ins" )

       if ! aa.nil? && ! mut.nil? && aa != "?" && mut != "?" && mut != "*" &&
          ! aa_pos_mut.end_with?( "fs" ) && ! aa_pos_mut.end_with?( "del" ) &&
          del_index.nil? && ins_index.nil?
         # Count the start codon as first alignment position
         pos = aa_pos_mut[1...-1].to_i
         record_severity( pos, "G" )
         @mutations << aa_pos_mut

         puts "Good: #{tokens[38]}\taa_pos_mut\t#{aa_pos_mut}"
       else
         puts "Bad: #{tokens[38]}\taa_pos_mut\t#{aa_pos_mut}"
       end  # if
    end  # if
  end  # while
end  # load_p53_mutations

################################################################################
def find_human( gene )
  hum_seq = nil
  @seqs.each do |name, seq|
    if seq.annotation[ "gene" ] == gene
      organism = seq.annotation[ "organism" ]
      hum_seq = seq if (organism == "Homo sapiens (Human)") || (organism == "Homo sapiens")
    end  # if
  end  # do

  if hum_seq.nil?
    puts "Homo sapiens sequence for gene #{gene} not found."
    return
  end  # if

  return hum_seq
end  # find_human

################################################################################
# Check mutations against human sequence.
def check_mutations( hum_seq )
  @variants = {}
  seq_data = hum_seq.sequence_data.delete( "." ).delete( "-" )
  @mutations.each do |aa_pos_mut|
    aa = aa_pos_mut[0]
    pos = aa_pos_mut[1...-1].to_i - 1
    mut = aa_pos_mut[-1]
    @variants[ pos+1 ] = {} if @variants[ pos+1 ].nil?
    @variants[ pos+1 ][ mut ] = true
    if seq_data[ pos ] != aa
      puts "Found aa #{seq_data[ pos ]} at #{pos} not expected #{aa} #{aa_pos_mut}"
    end  # if
  end  # do
 
  # Write the mutations report.
  for i in 0...seq_data.size do
     print "#{i+1}\t#{seq_data[i]}\t"
     if ! @variants[ i+1].nil?
       print "#{@variants[i+1].keys.sort.join}" 
     end  # if
     print "\n"
  end  # for
  puts "------------------------------------------------------------------------"
end  # check_mutations

################################################################################
# Summarize the MSA variation information by gene.
def summarize( gene_name, hum_seq )
  aa_variation = []
  genes = @variation.keys

  # Write header.
  print( "Position\tHuman position\tDisease\tMutations\tCons. Level" )
  genes.each do |gene|
    print( "\t#{gene}\tCons" )
    # print( "\t#{gene}\tAA\t#\tN\tCons" )
  end  # do
  print( "\n" )

  hum_pos = 0
  counts = {}
  positions = {}
  mut_positions = {}
  for i in 0...@max_len do
    if hum_seq[ i ] != "." && hum_seq[ i ] != '-'
      print( "#{i+1}\t#{hum_pos+1}\t" )
    else
      print( "#{i+1}\t\t" )
    end  # if
    mutations = 0
    genes_masks = {}
    if hum_seq[ i ] != "." && hum_seq[ i ] != '-'
      if ! @variants.nil? && (hum_pos+1 < @variants.size) && ! @variants[ hum_pos+1 ].nil?
        print "#{@severity[hum_pos+1].keys.sort.join}" if ! @severity[hum_pos+1].nil?
        print "\t#{@variants[hum_pos+1].keys.sort.join}" 
        mutations = @variants[hum_pos+1].keys.size
      else
        print "\t"
      end  # if
    else
      print "\t"
    end  # if

    # Compute the conservation level by gene
    cons_level = 0
    genes.each do |gene|
      if ! @variation[ gene ][ i ].nil?
        seen = @variation[ gene ][ i ].sort_by{ |k, v| v }.reverse.to_h
        cons = 0xFFFFF
        seen.each do |aa, count|
          cons &= CONS_MASK[ aa.upcase ]
        end  # do
        genes_masks[ gene ] = cons
      end  # if
    end  # do

    # Count the number of conserved genes that match the gene of interest.
    gene_cons = genes_masks[ gene_name ]
    cons_level = 0
    genes.each do |gene|
      if ! @variation[ gene ][ i ].nil? && ! @variation[ gene_name ][ i ].nil? && (@variation[ gene_name ][ i ].keys.size > 0)
        cons_level += 1 if ((genes_masks[ gene ] & gene_cons) > 0) && (@variation[ gene ][ i ].keys.size > 0)
      end  # if
    end  # do
    print "\t#{cons_level}"
    aa_variation << cons_level

    # Count up the positions by conservation level
    positions[ cons_level ] = 0 if positions[ cons_level ].nil?
    positions[ cons_level ] += 1

    mut_positions[ cons_level ] = 0 if mut_positions[ cons_level ].nil?
    mut_positions[ cons_level ] += 1 if mutations > 0
   
    # Summarize the data by gene 
    genes.each do |gene|
      print( "\t" )
      if @variation[ gene ][ i ].nil?
        print " "
      else 
        seen = @variation[ gene ][ i ].sort_by{ |k, v| v }.reverse.to_h
        cons = 0xFFFFF
        seen.each do |aa, count|
          print( "#{aa}:#{count} " )
          cons &= CONS_MASK[ aa.upcase ]
        end  # do
        (aa_max, count_max) = seen.first
        n = seen.keys.size
        cons_l = 'N'
        cons_l = 'C' if cons != 0 
        cons_l = ' ' if n < 1
        # print( "\t#{aa_max}\t#{count_max}\t#{n}\t#{cons_l}" )
        print( "\t#{cons_l}" )
        genes_masks[ gene ] = cons
        if (gene == gene_name) && (mutations > 0)
          counts[ cons_level ] = 0 if counts[ cons_level ].nil?
          counts[ cons_level ] += mutations
        end  # if
      end  # if
    end  # do
    print( "\n" )
    hum_pos += 1 if hum_seq[ i ] != "." && hum_seq[ i ] != '-'
  end  # for

  puts "--------------------------------------------------------------------"
  puts "Conservation\tMutations\tPositions\tMut. positions\tMutated"
  cons_names = counts.keys.sort
  cons_names.each do |cons|
    frac = 0.0
    frac = mut_positions[cons] * 1.0 / positions[ cons ] * 1.0 if !positions[ cons ].nil? && positions[ cons ] > 0
    puts "#{cons}\t#{counts[cons]}\t#{positions[cons]}\t#{mut_positions[cons]}\t#{frac}"
  end  # do

  return aa_variation
end  # summarize


################################################################################
# This method assumes residue.variation set by write_pymol_variation method.
def write_pdb_variation( seqs, pdb_file, chains, aa_variation )
  pdb_name = pdb_file.split( '.' )
  pdb_var_name = "#{pdb_name[0]}_var.pdb"
  puts "Writing to #{pdb_var_name}"
  pdb_var_file = OutputFile.new( pdb_var_name )
  pdb_var_file.open_file

  # Copy the PDB file.
  pdb_file = InputFile.new( pdb_file )
  pdb_file.open_file
  last_chain = " "
  chain_index = 0
  index = 0
  while ( pdb_file.is_end_of_file? == false )
    line = pdb_file.next_line
    if ( ( ! line.nil? ) && ( line[ 0, 6 ] == "ATOM  " ) )
      atom = Atom.new( line )

      # Check for a new PDB chain
      if ( atom.chain_id != last_chain )
        index = 0
        chain_index += 1 if (last_chain != " ")
        last_chain = atom.chain_id
      end  # if

      # puts "res_name: #{atom.res_name}, index = #{index}, chain = #{atom.chain_id}"
      index += 1 if ( ( atom.res_name <=> chains[ chain_index ][ index ].residue ) != 0 )

      residue_variation = chains[ chain_index ][ index ].variation

      # chains_res = chains[ chain_index ][ index ].amino_acid
      # puts "index = #{index}, chain: #{atom.chain_id} pdb residue: #{atom.res_name} chain residue: #{chains_res}"

      atom.temp_factor = format( "%6.2f", residue_variation )
      pdb_var_file.write( "#{atom.to_string}\n" )
    else
      pdb_var_file.write( line )  # copy the non-atom line
    end  # if
  end  # while

  pdb_file.close_file
  pdb_var_file.close_file
end  # method write_pdb_variation


################################################################################
# This method writes a PyMol script to color the residues by variation information.
def write_pymol_variation( seqs, pdb_file, chains, aa_variation )
  return if chains.length < 1
  pdb_name = pdb_file.split( '.' )
  pymol_name = "#{pdb_name[0]}.pymol"
  puts "Writing to #{pymol_name}"
  pymol_file = OutputFile.new( pymol_name )
  pymol_file.open_file
  # pymol_file.write( "load #{pdb_file}\n" )

  chains.each do |residues|
    index = 0
    pdb_seq_name = "#{pdb_name[0]}_#{residues[0].chain}"

    pdb_seq = seqs[ pdb_seq_name ]
    if ( ! pdb_seq.nil? )
      residues.each do |residue|
        while ( index < pdb_seq.sequence_data.length ) && 
              ( residue.amino_acid != pdb_seq.sequence_data[ index, 1 ] ) do
          index += 1
        end  # while

        if ( index < pdb_seq.sequence_data.length ) && 
           ( residue.amino_acid == pdb_seq.sequence_data[ index, 1 ] ) 
          color = Colors::select_color( aa_variation[ index ] )
          pymol_file.write( "color #{color}, resi #{residue.coordinate} and chain #{residue.chain}\n" )
          residue.variation = aa_variation[ index ]
        end  # if
      end  # do
    end  # if
  end  # do

  pymol_file.close_file
end  # method write_pymol_variation

################################################################################
def write_jmol( pdb_name, chain, fasta, aa_variation, residues )
  puts "Writing #{pdb_name}_#{chain}.jmol file"
  jmol_file = OutputFile.new( "#{pdb_name}_#{chain}.jmol" )
  jmol_file.open_file
  jmol_file.write( "load #{pdb_name}.pdb\n" )
  jmol_file.write( "select all\n" )
  jmol_file.write( "color [200, 200, 200]\n" )
  res_i = 0
  for i in 0...fasta.sequence_data.length do
    pos_aa = fasta.sequence_data[ i, 1 ]
    if ( pos_aa != "-" ) && ( pos_aa != "." ) && (res_i < residues.size)
      coordinate = residues[ res_i ].coordinate
      color = Colors::select_color( aa_variation[ i ] )
      jmol_file.write( "select #{coordinate}:#{chain}\n" )
      jmol_file.write( "color #{color}\n" )
      res_i += 1 
    end  # if
  end  # for

  jmol_file.close_file
end  # write_jmol


################################################################################
end  # class MsaFlux


###############################################################################
def main_method( seqs_file, mutations_file, gene_name, pdb_names )
  seqs_file = ARGV[0] if ARGV.length >= 1
  app = MsaFlux.new
  seqs = app.load_fastas( seqs_file )
  hum_seq = app.find_human( gene_name )
  puts "Found hum_seq" if ! hum_seq.nil?
  app.add_seqs
  if mutations_file.size > 0
    puts "calling load_mutations"
    app.load_mutations( gene_name, mutations_file )
    puts "calling check_mutations"
    app.check_mutations( hum_seq )
  end  # if
  puts "calling summarize"
  aa_variation = app.summarize( gene_name, hum_seq.sequence_data )

  # Write out the variation to a Jalview annotation file.
  pdb_app = ParsePdb.new
  pdb_names.each do |pdb_name|
    chains, letters = pdb_app.parse_file( "#{pdb_name}.pdb" )

    seqs.each do |name, fasta| 
      pdb_id = fasta.annotation[ "pdb" ]
      if pdb_id == pdb_name
        chain = fasta.annotation[ "chain" ]
        chain_index = nil
        for i in 0...letters.size do
          chain_index = i if (letters[i] == chain) && chain_index.nil?
        end  # for
  
        app.write_jmol( pdb_name, chain, fasta, aa_variation, chains[chain_index] )
      end  # if
    end  # do
  end  # do
end  # main_method

###############################################################################
# main_method( "f9_7XCm.mfa", "F9_disease.txt", "F9", ["1RFN", "8EPH"] )
# main_method( "f9f_mammals2.mfa", "F9_disease.txt", "F9", [] )
# main_method( "f9f.mfa", "F9_unknown.txt", "F9", ["1RFN", "8EPH"] )
main_method( "f9f.mfa", "F9_disease.txt", "F9", ["1RFN", "8EPH"] )

# main_method( "f9f_7XC.mfa", "F9_disease.txt", "F9", [] )

# main_method( "f9f.mfa", "", "F10", ["9CLI"] )
# main_method( "f9f.mfa", "", "F7", ["1CVW", "1O5D"] )
# main_method( "f9f.mfa", "", "PROC", ["1AUT"] )

# main_method( "hba.mfa", "HBA_mutations.txt", "HBA1" )
# main_method( "hbb.mfa", "HB_mutations.txt", "HBB" )
# main_method( "p53.mfa", "P53_mutations.txt", "TP53" )
# main_method( "brca2_dev.mfa", "brca2_mutations.txt", "BRCA2" )
# main_method( "brca1.mfa", "brca1_mutations.txt", "BRCA1" )

