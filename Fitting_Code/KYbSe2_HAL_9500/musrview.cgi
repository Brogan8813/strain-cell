#!/usr/bin/perl
#
# Copyright Zaher Salman and PSI LEM Group 2009.
# zaher.salman@psi.ch

######## Relevant subdirectories and urls ########
# May need modification on different servers
$WEBDIR   = "/~l_salman";
$REALDIR  = "/home/l_salman/public_html";
$BINDIR   = "/usr/local/bin";
$MAINPAGE = "/cgi-bin/musrview.cgi";

$OUTPUT      = $WEBDIR . "/msrfit_out";
$OUTPUT_REAL = $REALDIR . "/msrfit_out";

$SUMM_DIR = "/mnt/data/nemu/summ";

# Programs used
$MUSRFIT = $BINDIR . "/musrfit -t";
$MUSRVIEW  = $BINDIR . "/musrview --png";
$DUMPASCII = "$MUSRFIT --dump ascii";
$MSR2DAT   = $BINDIR . "/msr2dat";
#######################################################################

# Nothing need to be changed from here on
$EMPTY=q{};
$SPACE=q{ };
$COMMA=q{,};

# Additions to paremeters' names
$erradd = "d";
$minadd = "_min";
$maxadd = "_max";

%BeamLines = ( "LEM", "MUE4", "GPS", "PIM3", "LTF", "PIM3", "Dolly", "PIE1" , "GPD", "PIE1");

# Commands used often
$cln_out = "rm -f $OUTPUT_REAL/FILENAME*";
$cln     = "rm -f MINUIT2.* $OUTPUT_REAL/FILENAME* FILENAME.*";
$plotonly =
"$MUSRVIEW FILENAME.msr >> $OUTPUT_REAL/FILENAME.out; convert FILENAME\_0.png -crop 590x460+1+50 $OUTPUT_REAL/FILENAME.png; rm -f FILENAME\_0.png";
$fitplot =
"$MUSRFIT FILENAME.msr > $OUTPUT_REAL/FILENAME.out; $MUSRVIEW FILENAME.msr >> $OUTPUT_REAL/FILENAME.out; convert FILENAME\_0.png -crop 590x460+1+50 $OUTPUT_REAL/FILENAME.png; rm -f FILENAME\_0.png";
$dumpascii =
"$DUMPASCII FILENAME.msr > $OUTPUT_REAL/FILENAME_ascii.out; /bin/tar -cvzf $OUTPUT_REAL/FILENAME.tgz FILENAME*.dat >> $OUTPUT_REAL/FILENAME_ascii.out; rm -f FILENAME*.dat";
# TODO: Replace this with a call to $TABLE=MSR::ExportParams
$AllParameters{"Header"}=1;
$TABLE=MSR::ExportParams(\%AllParameters);
$msr2dat = "$MSR2DAT < FILENAME.msr > $OUTPUT_REAL/FILENAME_par.dat";

#######################################################################
######## Main body of code ########
use CGI;
use MSR;

my $in = new CGI;



#######################################################################
# Common to all steps
# If you are coming from a previous round pass in various parameters
PassIn();

# This is the content of the html page..
$Content = $EMPTY;

# This is just for temporary debugging html text
$TC = $EMPTY;

$Step=3;
$All{"RunNumbers"}="1965";
@FitTypes = ("Background","None","None");
$All{"FitType1"} = "Background";
$All{"FitType2"}="None";
$All{"FitType3"}="None";
$All{"FILENAME"} = "plotmsr";
$FITMINTYPE = "PLOT";
$FILENAME=$All{"FILENAME"};
$All{"LRBF"}="1,3";
$All{"BeamLine"}="LEM";
$All{"FitAsyType"}="Asymmetry";
$All{"YEAR"}=2009;
$All{"Tis"}=0;
$All{"Tfs"}=8;
$All{"BINS"}=100;
$All{"dAsy_1"}=0;
$All{"Asy_1"}=0;

# Put all input values in a hash
@AllP = $in->param();
$N   = $#AllP;
$i      = 0;
while ( $i <= $N ) {
    $One = $AllP[$i];
    $All{ $One } = $in->param($One);
    $TC=$TC."$One=".$All{ $One }."<br>";
#    $TC=$TC."$One"."<br>";
    ++$i;
}

#######################################################################
# Create musrfit .msr file and fit/plot the result
#######################################################################
($Full_T_Block,$Paramcomp_ref)= MSR::CreateMSR(\%All);
@Paramcomp = @$Paramcomp_ref;

$cmd = $plotonly;

# Fit and plot results
$cmd =~ s/FILENAME/$FILENAME/g;
$tmp = system("$cmd");

$Spectra = ( $#RUNS + 1 ) * ( $#TiVals + 1 );
if ( $RRF != 0 && $Spectra == 1 ) { $Spectra = 2; }

PrintOut();
PassOn();
SpitHTML();
exit(0);

######## Split functions and subroutines ########

########################
#sub SpitHTML
#
#This function prints the start of the feedback form web page.
########################
sub SpitHTML {
    print("Content-type: text/html; charset=iso-8859-1  \n\n");
    print(
        "<HTML>
<HEAD>
<TITLE>$TITLE</TITLE>
<META HTTP-EQUIV=\"Content-Type\" CONTENT=\"text/html; no-cache; charset=iso-8859-8-I\">
<META HTTP-EQUIV=REFRESH CONTENT=5>
</HEAD>
<BODY BGCOLOR=\"$BGCOLOR\" BACKGROUND=\"$BACKGROUND_URL\" TEXT=\"$TEXT_COLOR_NORMAL\">
$Content
$TC
<BR><HR>
If you have any problems please send me an <a href=\"mailto:zaher.salmam\@psi.ch\">email</a> about it <br>
</BODY>
</HTML>
"
    );
    return;
}
########################

########################
# Step 0
#
# Is the begining of the fitting pocess
# Take title and run numbers and the type of fitting function
########################
sub Step0 {

    # Prepare body of the HTML code
    $Content = $Content . "
Enter the label (default is run title)<br>
<br>
<form enctype=\"multipart/form-data\" action=\"$MAINPAGE\" method=\"post\">
<input type=\"text\" name=\"TITLE\" value=\"$TITLE\" size=\"60\">
<input type=\"hidden\" name=\"T_Keep\" value=\"$T_Keep\">
<input type=\"hidden\" name=\"TEMPERATURE\" value=\"$TEMPERATURE\">
<input type=\"hidden\" name=\"logx\" value=\"$logx\">
<input type=\"hidden\" name=\"logy\" value=\"$logy\">
<input type=\"hidden\" name=\"ltc\" value=\"$ltc\">
<br>
<br>
Enter [name] for output [name].msr file (optional) 
<input type=\"text\" name=\"FILENAME\" value=\"$FILENAME\">
<input type=\"hidden\" name=\"FN_Keep\" value=\"$FN_Keep\"><br>
<br>
Input the RUN numbers separated with commas<br>
<br>
<input type=\"text\" name=\"RunNumbers\" value=\"$RunNumbers\">  
On beam line 
<select name=\"BeamLine\">
INSERT_BEAMLINES_HERE
</select>
Year  
<select name=\"YEAR\">
INSERT_YEARS_HERE
</select>
<br>
<br>
Chose type of fitting function:<br>
<br>

                             
<table cellpadding=\"2\" cellspacing=\"2\" border=\"1\" width=\"20%\">
<tbody>
<tr>
<td> First Component </td><td> Second Component</td><td> Third Component</td>
</tr>
<tr>
<td>
<select name=\"FitType1\">
<option $FitSel1{\"Background\"} value=\"Background\">Constant Background</option>
<option $FitSel1{\"Exponential\"} value=\"Exponential\">Exponential</option>
<option $FitSel1{\"Gaussian\"} value=\"Gaussian\">Gaussian</option>
<option $FitSel1{\"Stretch\"} value=\"Stretch\">Stretch Exponential</option>
<option $FitSel1{\"ExponentialCos\"} value=\"ExponentialCos\">Exponential Cosine</option>
<option $FitSel1{\"GaussianCos\"} value=\"GaussianCos\">Gaussian Cosine</option>
<option $FitSel1{\"StretchCos\"} value=\"StretchCos\">Stretch Cosine</option>
<option $FitSel1{\"LDKTLF\"} value=\"LDKTLF\">Lorentzian Dynamic Kubo-Toyabe LF</option>
<option $FitSel1{\"GDKTLF\"} value=\"GDKTLF\">Gaussian Dynamic Kubo-Toyabe LF</option>
<option $FitSel1{\"LLFExp\"} value=\"LLFExp\">Lorentzian Kubo-Toyabe LF x Exp</option>
<option $FitSel1{\"GLFExp\"} value=\"GLFExp\">Gaussian Kubo-Toyabe LF x Exp</option>
<option $FitSel1{\"LLFSExp\"} value=\"LLFSExp\">Lorentzian Kubo-Toyabe LF x Str Exp</option>
<option $FitSel1{\"GLFSExp\"} value=\"GLFSExp\">Gaussian Kubo-Toyabe LF x Str Exp</option>
<option $FitSel1{\"Meissner\"} value=\"Meissner\">Meissner State Model</option>
<!option value=\"GaussianKTZF\">Gaussian Kubo-Toyabe ZF</option>
<!option value=\"GaussianKTLF\">Gaussian Kubo-Toyabe LF</option>
<!option value=\"DynamicKTZF\">Dynamic Kubo-Toyabe ZF</option>
</select>
</td>
<td>
<select name=\"FitType2\">
<option $FitSel2{\"None\"} value=\"None\">None</option>
<option $FitSel2{\"Background\"} value=\"Background\">Constant Background</option>
<option $FitSel2{\"Exponential\"} value=\"Exponential\">Exponential</option>
<option $FitSel2{\"Gaussian\"} value=\"Gaussian\">Gaussian</option>
<option $FitSel2{\"Stretch\"} value=\"Stretch\">Stretch Exponential</option>
<option $FitSel2{\"ExponentialCos\"} value=\"ExponentialCos\">Exponential Cosine</option>
<option $FitSel2{\"GaussianCos\"} value=\"GaussianCos\">Gaussian Cosine</option>
<option $FitSel2{\"StretchCos\"} value=\"StretchCos\">Stretch Cosine</option>
<option $FitSel2{\"LDKTLF\"} value=\"LDKTLF\">Lorentzian Dynamic Kubo-Toyabe LF</option>
<option $FitSel2{\"GDKTLF\"} value=\"GDKTLF\">Gaussian Dynamic Kubo-Toyabe LF</option>
<option $FitSel2{\"LLFExp\"} value=\"LLFExp\">Lorentzian Kubo-Toyabe LF x Exp</option>
<option $FitSel2{\"GLFExp\"} value=\"GLFExp\">Gaussian Kubo-Toyabe LF x Exp</option>
<option $FitSel2{\"LLFSExp\"} value=\"LLFSExp\">Lorentzian Kubo-Toyabe LF x Str Exp</option>
<option $FitSel2{\"GLFSExp\"} value=\"GLFSExp\">Gaussian Kubo-Toyabe LF x Str Exp</option>
<option $FitSel2{\"Meissner\"} value=\"Meissner\">Meissner State Model</option>
<!option value=\"GaussianKTZF\">Gaussian Kubo-Toyabe ZF</option>
<!option value=\"GaussianKTLF\">Gaussian Kubo-Toyabe LF</option>
<!option value=\"DynamicKTZF\">Dynamic Kubo-Toyabe ZF</option>
<!option value=\"DynamicKTLF\">Dynamic Kubo-Toyabe LF</option>
</select>
</td>
<td>
<select name=\"FitType3\">
<option $FitSel3{\"None\"} value=\"None\">None</option>
<option $FitSel3{\"Background\"} value=\"Background\">Constant Background</option>
<option $FitSel3{\"Exponential\"} value=\"Exponential\">Exponential</option>
<option $FitSel3{\"Gaussian\"} value=\"Gaussian\">Gaussian</option>
<option $FitSel3{\"Stretch\"} value=\"Stretch\">Stretch Exponential</option>
<option $FitSel3{\"ExponentialCos\"} value=\"ExponentialCos\">Exponential Cosine</option>
<option $FitSel3{\"GaussianCos\"} value=\"GaussianCos\">Gaussian Cosine</option>
<option $FitSel3{\"StretchCos\"} value=\"StretchCos\">Stretch Cosine</option>
<option $FitSel3{\"LDKTLF\"} value=\"LDKTLF\">Lorentzian Dynamic Kubo-Toyabe LF</option>
<option $FitSel3{\"GDKTLF\"} value=\"GDKTLF\">Gaussian Dynamic Kubo-Toyabe LF</option>
<option $FitSel3{\"LLFExp\"} value=\"LLFExp\">Lorentzian Kubo-Toyabe LF x Exp</option>
<option $FitSel3{\"GLFExp\"} value=\"GLFExp\">Gaussian Kubo-Toyabe LF x Exp</option>
<option $FitSel3{\"LLFSExp\"} value=\"LLFSExp\">Lorentzian Kubo-Toyabe LF x Str Exp</option>
<option $FitSel3{\"GLFSExp\"} value=\"GLFSExp\">Gaussian Kubo-Toyabe LF x Str Exp</option>
<option $FitSel3{\"Meissner\"} value=\"Meissner\">Meissner State Model</option>
<!option value=\"GaussianKTZF\">Gaussian Kubo-Toyabe ZF</option>
<!option value=\"GaussianKTLF\">Gaussian Kubo-Toyabe LF</option>
<!option value=\"DynamicKTZF\">Dynamic Kubo-Toyabe ZF</option>
<!option value=\"DynamicKTLF\">Dynamic Kubo-Toyabe LF</option>
</select>
</td>
</tr>
</tbody>
</table>
<br>
<br>
<table cellpadding=\"2\" cellspacing=\"2\" border=\"1\" width=\"20%\">
<tbody>
<tr>
<td>
From time t<sub>i</sub>=<br>\[&mu;sec\]<input type=\"text\" name=\"Tis\" value=\"$Tis\">
</td>
<td>
To time t<sub>f</sub>=<br>\[&mu;sec\]<input type=\"text\" name=\"Tfs\" value=\"$Tfs\">
</td>
<td>
Binning factor=<br>[points]<input type=\"text\" name=\"BINS\" value=\"$BINS\">
</td>
</tr>
</tbody>
</table>
<br>
Fit type <select name=\"FitAsyType\">
<option $FitAsyType{\"Asymmetry\"} value=\"Asymmetry\">Asymmetry</option>
<option $FitAsyType{\"SingleHist\"} value=\"SingleHist\">Single Histogram</option>
<!option $FitAsyType{\"RotRF\"} value=\"RotRF\">Rotating Reference Frame</option>
</select> 
Histograms: <input type=\"text\" name=\"LRBF\" value=\"$LRBF\">
<br>
<br>
<!RRF Frequency in MHz (Default 0, no RRF) = <input type=\"text\" name=\"RRF\" value=\"$RRF\">
<br>
PASS_ON_HTML_CODE
<input type=\"hidden\" name=\"go\" value=\"1\"><br>
<input type=\"reset\" value=\"Reset\"><input type=\"submit\" value=\"Next>\"></form>
";

    # Get current year
    ( $sec, $min, $hour, $mday, $mon, $year, $wday, $yday, $isdst ) =
      localtime( time() );
    $year  = $year + 1900;
    $Years = $EMPTY;

    # Creat a drop down menu for years from 1994 until current
    for ( $i = $year ; $i >= 1994 ; $i-- ) {
#    for ($i=1994..$year) {
        $Years =
	    $Years . "     <option $YEARSel{\"$i\"} value=\"$i\">$i</option>";
    }

    for my $BeamLine ( keys %BeamLines ) {
        $BeamLineDDM = $BeamLineDDM
          . "<option $BeamSel{\"$BeamLine\"} value=\"$BeamLine\">$BeamLine</option>\n";
    }

    # Insert the years into the HTML code
    $Content =~ s/INSERT_YEARS_HERE/$Years/g;

    # Insert the beamlines into the HTML code
    $Content =~ s/INSERT_BEAMLINES_HERE/$BeamLineDDM/g;
    return;
}
########################


########################
# PrintOut
#
# Make nice plot and preset values of fit parameters nicely
########################
sub PrintOut {

    $Content = $Content . "
<center>
<form enctype=\"multipart/form-data\" action=\"$MAINPAGE\" method=\"get\">
<table cellpadding=\"2\" cellspacing=\"2\" border=\"2\" >
<tbody>
<tr>
<td colspan=\"7\" align=\"middle\" bgcolor=\"#E0E0E0\">
<font color=\"#FF0000\"><i>
$TITLE
</i></font>
</td>
</tr>
<tr>
<td colspan=\"1\" valign=\"top\" style=\"width: 90px\">
<table cellspacing=\"2\" border=\"2\">
<tbody>
 <tr>
  <td>
   <select name=\"Minimization\" style=\"width: 90px\">
    <option $MinSel{\"MIGRAD\"} value=\"MIGRAD\">MIGRAD</option>
    <option $MinSel{\"MINIMIZE\"} value=\"MINIMIZE\">MINIMIZE</option>
    <option $MinSel{\"SIMPLEX\"} value=\"SIMPLEX\">SIMPLEX</option>
   </select>
  </td>
 </tr>
 <tr>
  <td>
   <select name=\"ErrorCalc\" style=\"width: 90px\">
    <option $ErrSel{\"HESSE\"} value=\"HESSE\">HESSE</option>
    <option $ErrSel{\"MINOS\"} value=\"MINOS\">MINOS</option>
   </select>
  </td>
 </tr>
 <tr>
  <td>
   <input type=\"submit\" name=\"go\" value=\"FIT\" style=\"width: 90px\">
  </td>
 </tr>
</tbody>
</table>
<td colspan=\"5\">
<center>
<table cellspacing=\"2\" border=\"2\" bgcolor=\"#E0E0E0\">
<tbody>
 <tr>
  <img src=\"$OUTPUT/$FILENAME.png\" width=\"400\" align=middle>
 </tr>
 <tr>
  <td colspan=\"3\">
   RUN numbers separated with commas<br>
   <input type=\"text\" name=\"RunNumbers\" value=\"$RunNumbers\"  size=\"40\">
  </td>
 </tr>
 <tr>
  <td>
   t<sub>i</sub>= <input type=\"text\" name=\"Tis\" value=\"$Tis\"  size=\"10\">
  </td>
  <td>
   t<sub>f</sub>= <input type=\"text\" name=\"Tfs\" value=\"$Tfs\" size=\"10\">
  </td>
  <td>
   Bin= <input type=\"text\" name=\"BINS\" value=\"$BINS\" size=\"10\">
  </td>
 </tr>
</tbody>
</table>
</center>
</td>
<td valign=\"top\"  style=\"width: 90px\">
<center>
<table cellspacing=\"2\" border=\"2\"  bgcolor=\"#E0E0E0\">
<tbody>
<tr>
<td style=\"width: 90px\">
   Log x <input type=\"checkbox\" name=\"logx\" value=\"y\" $logxcheck>
</td>
</tr>
<tr>
<td>
   Log y <input type=\"checkbox\" name=\"logy\" value=\"y\" $logycheck>
</td>
</tr>
<tr>
<td>
   &tau; cor. <input type=\"checkbox\" name=\"ltc\" value=\"y\" $ltccheck>
</td>
</tr>
<tr>
<td>
X,Y range<br>
Xi= <input type=\"text\" name=\"Xi\" value=\"$Xi\" size=\"3\"> <br>
Xf= <input type=\"text\" name=\"Xf\" value=\"$Xf\" size=\"3\"> <br>
Yi= <input type=\"text\" name=\"Yi\" value=\"$Yi\" size=\"3\"> <br>
Yf= <input type=\"text\" name=\"Yf\" value=\"$Yf\" size=\"3\"> <br>
</td>
</tr>
 <tr>
  <td>
   <input type=\"submit\" name=\"go\" value=\"PLOT\" style=\"width: 90px\">
  </td>
 </tr>
 <tr>
  <td>
   <input type=\"submit\" name=\"go\" value=\"Restart\" style=\"width: 90px\">
  </td>
 </tr>
</tbody>
</table>
</center>
</td>
</tr>
<tr>
<td colspan=\"7\">
<font color=\"#FF0000\"><i>
INSERT_CHI_LINE_HERE
</i></font>
</td>
</tr>
<tr bgcolor=\"#FFFF99\">
<td></td><td style=\"width: 90px\">RUN \#</td><td style=\"width: 90px\">Name</td><td style=\"width: 90px\">Value</td><td style=\"width: 90px\">Error</td><td style=\"width: 90px\">Min</td><td style=\"width: 90px\">Max</td>
</tr>
INSERT_PARAMETERS_TABLE_HERE
</tbody></table>
</td>
</tr>
</tbody>
</table>
PASS_ON_HTML_CODE
</form>
</center>
<hr>Download <a href=\"$OUTPUT/$FILENAME.msr\">$FILENAME.msr</a>.
<br>Download ascii files <a href=\"$OUTPUT/$FILENAME.tgz\">$FILENAME.tgz</a>.
<br>Download parameters table file <a href=\"$OUTPUT/$FILENAME\_par.dat\">$FILENAME\_par.dat</a>.
";

    # Initialize the extra pass on parameters
    system("cp -f $FILENAME.* $OUTPUT_REAL/.; chmod -R a+r $OUTPUT_REAL");

    # Reset the values of the TITLE and FILENAME if default was chosen
    if ( $T_Keep == 1 ) {
        $TITLE = "TITLE";
    }
    if ( $FN_Keep == 1 ) {
        $FILENAME = "RUN";
    }

    # Check log x and/or log y by default depending on previous setting
    if ( $logx eq "y" ) {
        $logxcheck = "checked";
    }
    else {
        $logxcheck = $EMPTY;
    }
    if ( $logy eq "y" ) {
        $logycheck = "checked";
    }
    else {
        $logycheck = $EMPTY;
    }

    # Check lifetime correction by default depending on previous settings
    if ( $ltc eq "y" ) {
        $ltccheck = "checked";
    }
    else {
        $ltccheck = $EMPTY;
    }

    # Reset log x and log y flags
    $logx = "n";
    $logy = "n";
    $ltc  = "n";

    $Param_Table = $EMPTY;
    open( IFILE,q{<}, "$FILENAME.msr" );
    @lines = <IFILE>;
    close(IFILE);

    # Get Chi line and reformat
    @Chi_Line = grep { /chisq/ } @lines;
    if ( $TITLE eq $EMPTY || $TITLE eq "TITLE" ) { $TITLE = $lines[0]; }
    if ( $Chi_Line[0] eq $EMPTY ) { $Chi_Line[0] = "Fit did not converge yet"; }

# Remove comment lines
    @lines = grep {!/^\#/} @lines;
# Remove empty lines
    @lines = grep {/\S/} @lines;

# Identify different blocks
    $i=0;
    foreach $line (@lines)
    {
	if (grep {/FITPARAMETER/} $line) {$NFITPARAMETERS=$i;}
	if (grep {/THEORY/} $line) { $NTHEORY=$i;} 
	if ((grep {/RUN/} $line) & $NRUN==0) { $NRUN=$i;} 
	$i++;
    }
    @FPBlock=@lines[$NFITPARAMETERS+1..$NTHEORY-1];
    @TBlock=@lines[$NTHEORY+1..$NRUN-1];

    foreach my $line (@FPBlock) {
# TODO: Better treatement for FPBlock is to remove lines starting with # or empty.
	$line =~ s/\n//g;
	
	(
	 $tmp, $order, $Param, $value, $error, $errorp, $minvalue,
	 $maxvalue
	 ) = split(/\s+/,$line);
#	$TC=$TC.$line."<br>";
#	$TC=$TC."$tmp,$order,$Param,$value,$error,$errorp,$minvalue,$maxvalue<br>";
# Take the number/order of the spectrum
	@itmp = split( /\_/, $Param );
		
	# If it is a multiple fit take also the run number
	if ( $itmp[1] ne $EMPTY ) {
	    if ( $RUNS[ $itmp[1] - 1 ] ne $RUN ) {
		$RUN  = $RUNS[ $itmp[1] - 1 ];
		$PRUN = $RUN;
	    }
	    else {
		$PRUN = $SPACE;
	    }
	}
		
	# Keep the values from the fit for the next round..
	$errParam = $erradd . $Param;
	$minParam = $Param . $minadd;
	$maxParam = $Param . $maxadd;
	if ( $value eq $EMPTY ) {
	    
	    # Take original defaults
	    ( $Param_ORG, $tmp ) = split( '_', $Param );
	    $value    = $Defaults{$Param_ORG};
	    $error    = $Defaults{ join( $EMPTY, $erradd, $Param_ORG ) };
	    $minvalue = $Defaults{ join( $EMPTY, $Param_ORG, $minadd ) };
	    $maxvalue = $Defaults{ join( $EMPTY, $Param_ORG, $maxadd ) };
	}
	else {
	    
	    # This is the trick to make an expression from the names :)
	    $$Param    = $value;
	    $$errParam = $error;
	    $$minParam = $minvalue;
	    $$maxParam = $maxvalue;
	}
		
	#	    $TC=$TC."$order,$Param,$value,$error,$errorp,$minvalue,$maxvalue<br>";
	
	$Param_Table = $Param_Table . "
<tr>
<td>$order</td>
<td>$PRUN</td>
<td bgcolor=\"#99CCFF\">$Param</td>
<td><input type=\"text\" name=\"$Param\" value=\"$value\" size=\"14\"></td>
<td><input type=\"text\" name=\"$erradd$Param\" value=\"$error\" size=\"14\"></td>
<td><input type=\"text\" name=\"$Param$minadd\" value=\"$minvalue\" size=\"11\"></td>
<td><input type=\"text\" name=\"$Param$maxadd\" value=\"$maxvalue\" size=\"11\"></td>
</tr>
";
    }
    $Content =~ s/INSERT_PARAMETERS_TABLE_HERE/$Param_Table/g;
    $Content =~ s/INSERT_CHI_LINE_HERE/$Chi_Line[0]/g;
    return;
}    #PrintOut
########################

########################
#This subroutine adds the parameters to pass on
########################

sub PassOn {
    @All = $in->param();
    $N   = $#All;

    # For the initialize parameters step do not pass the parameters themselves

    if ( $in->param("go") == 2 ) {
        for ($i=0..$N) {
            $find = substr( $All[$i], 0, 5 );
            if ( $find eq "Alpha" || $find eq "N0" || $find eq "NBg" ) {
                $tmp = $i;
                $i   = $N;
                $N   = $tmp - 1;
            }
        }
    }
    $PassOn = $EMPTY;
    $i      = 0;
    while ( $i <= $N ) {
        $One = $All[$i];
        if ( $One ne $EMPTY && $One ne "go" ) {

            #	    if ($Step == 1 && substr($One,0,3) ne "Sh\_") {
            if ( $$One ne $EMPTY ) {
                $OneValue = $$One;
            }
            else {
                $OneValue = $in->param($One);
                if ( $OneValue == 0 && $One ne "TITLE" ) { $OneValue = 0; }
            }

            # Exclude logx logy ltx
            #		if ($One ne "ltc" && $One ne "logx" && $One ne "logy") {
            $PassOn = $PassOn
              . "<input type=\"hidden\" name=\"$One\" value=\"$OneValue\">\n";

            #		}
            #	    }
            #	    }
        }
        ++$i;
    }
    $Content =~ s/PASS_ON_HTML_CODE/$PassOn/g;
    return;
}

########################
#This subroutine takes the parameters to pass in
########################
sub PassIn {
    $RunNumbers = $in->param("RunNumbers");
    $RunNumbers =~ s/[\ \.\~\/\&\*\[\;\>\<\^\$\(\)\`\|\]\'\@]/,/g;
    @RUNS = split( /,/, $RunNumbers );

    #    $TC=$TC."<br>RunNumbers=".$RunNumbers."   \@RUNS=".$RUNS[0]."<br>";

    $YEAR = $in->param("YEAR");
    %YEARSel = ( "$YEAR", "selected=\"selected\"" );

    $BeamLine = $in->param("BeamLine");
    if ( $BeamLine eq "LEM" ) {
        $LEMSel = "selected=\"selected\"";
    }
    elsif ( $BeamLine eq "GPS" ) {
        $GPSSel = "selected=\"selected\"";
    }
    elsif ( $BeamLine eq "LTF" ) {
        $LTFSel = "selected=\"selected\"";
    }
    elsif ( $BeamLine eq "GPD" ) {
        $GPDSel = "selected=\"selected\"";
    }
    else {
        $BeamLine eq "Dolly";
        $DollySel = "selected=\"selected\"";
    }

    # Take the values which were passed on...
    $TITLE       = $in->param("TITLE");
    $TEMPERATURE = $in->param("TEMPERATURE");

    $FILENAME = $in->param("FILENAME");
    $FILENAME =~ s/[\.\~\/\&\*\[\;\>\<\^\$\(\)\`\|\]\'\@]//g;
    $FILENAME =~ s/ /_/g;

    $BeamLine = $in->param("BeamLine");
    if ( $BeamLine eq $EMPTY ) {
        %BeamSel = ( "LEM", "selected=\"selected\"" );
    }
    else {
        %BeamSel = ( "$BeamLine", "selected=\"selected\"" );
    }

    $Minimization = $in->param("Minimization");
    if ( $Minimization eq $EMPTY ) {
	%MinSel = ("MIGRAD", "selected=\"selected\"" );
    }
    else {
	%MinSel = ( "$Minimization", "selected=\"selected\"" );
    }

    $ErrorCalc = $in->param("ErrorCalc");
    if ( $ErrorCalc eq $EMPTY ) {
	%ErrSel = ("HESSE", "selected=\"selected\"" );
    }
    else {
	%ErrSel = ( "$ErrorCalc", "selected=\"selected\"" );
    }

    $FitType1 = $in->param("FitType1");
    $FitType2 = $in->param("FitType2");
    $FitType3 = $in->param("FitType3");
    if ( $FitType1 eq $EMPTY ) {
        %FitSel1 = ( "ExponentialCos", "selected=\"selected\"" );
    }
    else {
        %FitSel1 = ( "$FitType1", "selected=\"selected\"" );
    }
    if ( $FitType2 eq $EMPTY ) {
        %FitSel2 = ( "None", "selected=\"selected\"" );
    }
    else {
        %FitSel2 = ( "$FitType2", "selected=\"selected\"" );
    }
    if ( $FitType3 eq $EMPTY ) {
        %FitSel3 = ( "None", "selected=\"selected\"" );
    }
    else {
        %FitSel3 = ( "$FitType3", "selected=\"selected\"" );
    }

    foreach my $FitType ( $FitType1, $FitType2, $FitType3 ) {
        if ( $FitType ne "None" ) { push( @FitTypes, $FitType ); }
    }
    $BINS = $in->param("BINS");
    $Tis  = $in->param("Tis");
    $Tfs  = $in->param("Tfs");

    $Xi = $in->param("Xi");
    $Xf = $in->param("Xf");
    $Yi = $in->param("Yi");
    $Yf = $in->param("Yf");

    # Initail value if empty
    if ( $BINS eq $EMPTY ) { $BINS = 100; }
    if ( $Tis  eq $EMPTY ) { $Tis  = 0; }
    if ( $Tfs  eq $EMPTY ) { $Tfs  = 8; }

    $BINS =~ s/[\ \~\/\&\*\[\;\>\<\^\$\(\)\`\|\]\'\@]/,/g;
    $Tis  =~ s/[\ \~\/\&\*\[\;\>\<\^\$\(\)\`\|\]\'\@]/,/g;
    $Tfs  =~ s/[\ \~\/\&\*\[\;\>\<\^\$\(\)\`\|\]\'\@]/,/g;

    @BINVals = split( /,/, $BINS );
    @TiVals  = split( /,/, $Tis );
    @TfVals  = split( /,/, $Tfs );

    $j = 0;
    foreach my $Ti (@TiVals) {

        #Check conditions on numbers
        #    $BINS = int($BINS);
        $BIN = $BINVals[$j];
        $Tf  = $TfVals[$j];
        if ( $BIN <= 0 ) { $BINVals[$j] = 100; }
        if ( $Ti > $Tf ) {
            $tmp        = $Tf;
            $TfVals[$j] = $Ti;
            $TiVals[$j] = $tmp;
        }
        if ( $Ti < 0  || $Ti > 13 ) { $TiVals[$j] = 0.0; }
        if ( $Tf <= 0 || $Tf > 13 ) { $TfVals[$j] = 10; }

        $LRBF = $in->param("LRBF");
        if ( $LRBF eq $EMPTY ) {
            $LRBF = "1,3";
        }
        @Hists = split( /,/, $LRBF );

        $RRF = $in->param("RRF");
        ++$j;
    }
    $BINS = join( $COMMA, @BINVals );
    $Tis  = join( $COMMA, @TiVals );
    $Tfs  = join( $COMMA, @TfVals );

    $logx = $in->param("logx");
    $logy = $in->param("logy");
    $ltc  = $in->param("ltc");

    # Initail value if empty
    if ( $logx ne "y" ) {
        $logx = "n";
    }
    else {
        $logxcheck = "checked";
    }
    if ( $logy ne "y" ) {
        $logy = "n";
    }
    else {
        $logycheck = "checked";
    }
    if ( $ltc ne "y" ) {
        $ltc = "n";
    }
    else {
        $ltccheck = "checked";
    }

    # Fit type: Asymmetry, Single Histogram, or Rotatting Reference Frame
    $FitAsyType = $in->param("FitAsyType");
    if ( $FitAsyType eq $EMPTY ) {
        %FitAsyType = ( "Asymmetry", "selected=\"selected\"" );
    }
    else {
        %FitAsyType = ( "$FitAsyType", "selected=\"selected\"" );
    }

    return;
}

########################
# ExtractInfo
########################
# Uset to extract information from summary files
sub ExtractInfo {
    my ($RUN,$YEAR,$Arg) = @_;
    my $Summ_File_Name = "lem" . substr( $YEAR, 2 ) . "_" . $RUN . ".summ";
    my $SummFile = "$SUMM_DIR/$YEAR/$Summ_File_Name";

    open( SFILE,q{<}, "$SummFile" );
    my @lines = <SFILE>;
    close(SFILE);

    if ( $Arg eq "TITLE" ) {
        $RTRN_Val = $lines[3];
        $RTRN_Val =~ s/\n//g;

        #	$RTRN_Val =~ s/[\.\~\/\&\*\[\;\>\<\^\$\(\)\`\|\]\'\@]//g;
    }
    elsif ( $Arg eq "Temp" ) {
        foreach my $line (@lines) {
            if ( $line =~ /Mean Sample_CF1/ ) {
                ( my $tmp, my $T )   = split( /=/,  $line );
                ( $T,   $tmp ) = split( /\(/, $T );
                $RTRN_Val = $T;
            }
        }

    }
    elsif ( $Arg eq "Field" ) {
        foreach my $line (@lines) {
            if ( $line =~ /Mean B field/ ) {
                ( $tmp, my $B )   = split( /=/,  $line );
                ( $B,   $tmp ) = split( /\(/, $B );
                $RTRN_Val = $B;
            }
        }
    }
    elsif ( $Arg eq "Energy" ) {
        foreach my $line (@lines) {
            if ( $line =~ /implantation energy/ ) {
                ( my $tmp1, my $tmp2, my $E ) = split( /=/, $line );
                ( $E, $tmp ) = split( /keV/, $E );
                $RTRN_Val = $E;
            }
        }

    }
    return;
}

# Uset to extract information from log files
sub ExtractInfoBulk {
    my ($RUN,$YEAR,$Arg) = @_;

    my $Summ_File_Name = "lem" . substr( $YEAR, 2 ) . "_" . $RUN . ".summ";
    my $SummFile = "$SUMM_DIR/$YEAR/$Summ_File_Name";

    open( SFILE,q{<}, "$SummFile" );
    @lines = <SFILE>;
    close(SFILE);

    if ( $Arg eq "TITLE" ) {
        $RTRN_Val = $lines[3];
        $RTRN_Val =~ s/\n//g;

        #	$RTRN_Val =~ s/[\.\~\/\&\*\[\;\>\<\^\$\(\)\`\|\]\'\@]//g;
    }
    elsif ( $Arg eq "Temp" ) {
        foreach my $line (@lines) {
            if ( $line =~ /Mean Sample_CF1/ ) {
                ( my $tmp, my $T )   = split( /=/,  $line );
                ( $T,   $tmp ) = split( /\(/, $T );
                $RTRN_Val = $T;
            }
        }

    }
    elsif ( $Arg eq "Field" ) {
        foreach my $line (@lines) {
            if ( $line =~ /Mean B field/ ) {
                ( $tmp, my $B )   = split( /=/,  $line );
                ( $B,   $tmp ) = split( /\(/, $B );
                $RTRN_Val = $B;
            }
        }
    }
    elsif ( $Arg eq "Energy" ) {
        foreach my $line (@lines) {
            if ( $line =~ /implantation energy/ ) {
                ( my $tmp1, my $tmp2, my $E ) = split( /=/, $line );
                ( $E, $tmp ) = split( /keV/, $E );
                $RTRN_Val = $E;
            }
        }

    }
    return;
}

