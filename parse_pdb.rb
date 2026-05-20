
require 'input_file.rb'
require 'residue.rb'

################################################################################
# Object class for extracting the peptide chain sequences from a PDB file.
#        
# Author::    	Darrell O. Ricke, Ph.D.  (mailto: d_ricke@yahoo.com)
# Copyright:: 	Copyright (c) 2000 Darrell O. Ricke, Ph.D., Paragon Software
# License::   	GNU GPL license  (http://www.gnu.org/licenses/gpl.html)
# Contact::   	Paragon Software, 1314 Viking Blvd., Cedar, MN 55011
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

class ParsePdb


################################################################################
# This method parses a PDB file for the amino acid residues.
def parse_file( file_name )
  chains = []  				# Array of structure chains
  letters = []                          # PDB chain letters
  chain_index = 0
  chains[ chain_index ] = []		# First struture chain
  last_chain = nil
  last_coord = ""
  pdb_file = InputFile.new( file_name )
  pdb_file.open_file
  while ( pdb_file.is_end_of_file? == false )
    line = pdb_file.next_line

    if ( line.length > 26 )
      if ( line[ 0, 4 ].include?( "ATOM") ) || ( ( line[ 0, 4 ] == "HETA" ) && ( line[ 17, 3] == "CGU" ) )
        aa3 = line[ 17, 3 ].strip
        chain = line[ 21, 2 ].strip
        last_chain = chain if last_chain.nil?

        # Check for a new chain.
        if ( ( chain <=> last_chain ) != 0 )
          letters << last_chain
          chain_index += 1
          chains[ chain_index ] = [] 
          last_coord = ""
        end  # if
        coord = line[ 23, 5 ].strip

        if ( ( coord <=> last_coord ) != 0 )
          residue = Residue.new( aa3, chain, coord )
          chains[ chain_index ] << residue
        end  # if

        last_chain = chain
        last_coord = coord
      end  # if
    end  # if
  end  # while
  pdb_file.close_file
  letters << last_chain

  return chains, letters
end  # method parse_file

end  # class ParsePdb


################################################################################
def test_parse_pdb
  app = ParsePdb.new
  chains, letters = app.parse_file( "8EPH.pdb" )
  puts ""
  for i in 0...chains.size do
  # chains.each do |residues|
    residues = chains[i]
    seq = ""
    residues.each do |residue|
      seq += residue.amino_acid
    end  # do

    puts "#{letters[i]}: #{seq}"
  end  # do
end  # method test_parse_pdb

# test_parse_pdb()
