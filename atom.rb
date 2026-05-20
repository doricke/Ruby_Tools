
###############################################################################
# This class provides an object model for a PDB file ATOM line.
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
###############################################################################

class Atom

attr_accessor :line
attr_accessor :record_name
attr_accessor :serial
attr_accessor :name
attr_accessor :alt_loc
attr_accessor :res_name
attr_accessor :chain_id
attr_accessor :res_seq
attr_accessor :i_code
attr_accessor :x
attr_accessor :y
attr_accessor :z
attr_accessor :occupancy
attr_accessor :temp_factor
attr_accessor :element
attr_accessor :charge


###############################################################################
# Create a new FASTA sequence object.
def initialize( line )
  @record_name = "      "
  @serial = "     "
  @name = "    "
  @alt_loc = " "
  @res_name = "   "
  @chain_id = " "
  @res_seq = "    "
  @i_code = " "
  @x = "        "
  @y = "        "
  @z = "        "
  @occupancy = "      "
  @temp_factor = "      "
  @element = "  "
  @charge = "  "
  @line = line
  parse_line
end  # method initialize


###############################################################################
# This method parses an ATOM line from a PDB file.
def parse_line
  @line = "                                                                                "  if line.nil?
  @record_name = line[  0...6 ]   if line.length > 1
  @serial      = line[  6...11 ]  if line.length > 6
  @name        = line[ 11...16 ]  if line.length > 11
  @alt_loc     = line[ 16...17 ]  if line.length > 16
  @res_name    = line[ 17...20 ]  if line.length > 17
  @chain_id    = line[ 21...22 ]  if line.length > 21
  @res_seq     = line[ 22...26 ]  if line.length > 22
  @i_code      = line[ 26...27 ]  if line.length > 26
  @x           = line[ 30...38 ]  if line.length > 30
  @y           = line[ 38...46 ]  if line.length > 38
  @z           = line[ 46...54 ]  if line.length > 46
  @occupancy   = line[ 54...60 ]  if line.length > 54
  @temp_factor = line[ 60...66 ]  if line.length > 60
  @element     = line[ 76...78 ]  if line.length > 76
  @charge      = line[ 78...80 ]  if line.length > 78
end  # method parse_line


###############################################################################
def to_string
  return "#{@record_name}#{@serial}#{@name}#{@alt_loc}#{@res_name} " +
      "#{@chain_id}#{@res_seq}#{@i_code}   #{@x}#{@y}#{@z}" +
      "#{@occupancy}#{@temp_factor}          #{@element}#{@charge}"
end  # method to_string


###############################################################################

end  # Atom

