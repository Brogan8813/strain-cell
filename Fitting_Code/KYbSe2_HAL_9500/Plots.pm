# Package to be used with TrimSP javascript GUI
# This is different from the package used for the QT GUI.
package Plots;

use strict;

# This subroutine takes 2D array data as input and produces data block for javascript
sub dataPlot ()
{
    my ($data_ref) = @_;
    my $Rows="data.addColumn('Y', 'X');\n";
    my @data = @$data_ref;
    my @x = ();
    my $NRows =  $#data;
    my $NCols = 0;
    for (my $i=0;$i <= $NRows; $i++) {
	$curren_len = $#{$data[$i]};
	if ($curren_len > $NCols) {
	    $NCols = $curren_len;
	    @x=@{$data[$i]};
	}
    }

    my @tmp1 = split(/\s+/,$x[1]);
    my @tmp2 = split(/\s+/,$x[2]);
    my $dz = 0.1*($tmp2[1]-$tmp1[1]);
    my $zval = 0;

    foreach (@SValues) {
	$Rows = $Rows."data.addColumn('number', 'E=$_ keV');\n";
    }
    $Rows = $Rows."data.addRows([\n";

    for (my $j=0; $j <= $NCols ; $j++) {
	$curren_len = 0;
	$zval = $dz*$j;
	$Rows=$Rows."[$zval, ";
	for (my $i=0;$i <= $NRows; $i++) {
	    my @tmp = split(/\s+/,$data[$i][$j]);
	    $Rows=$Rows.$tmp[2].",";
	    $curren_len++;
	}
	# find longest row
	$Rows=$Rows."],";
    }
    # Remove last comma
    $Rows =~ s/,$//;

    $Rows = $Rows."]);\n";

#    $Rows =~ s/\n/\\n/g;
    return($Rows);
}
    

1;
