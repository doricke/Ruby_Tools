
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

class Colors

################################################################################
# This method assigns a color based upon the level of variation observed.
def self.select_color( aa_var )
  case aa_var
    when 0
      return 'blue'
    when 1
      return 'cyan'
    when 2
      return 'green'
    when 3
      return 'yellow'
    when 4
      return 'orange'
    when 5
      return 'pink'
    when 6
      return 'red'
    else
      return 'magenta'
  end  # case
end  # method select color

################################################################################
end  # class Colors

