import graph;
import patterns;
import descr;
import W3W_tools;

//add("crosshatch", crosshatch(.7mm, .8*cyan+.1*blue));
//add("crosshatchdense", crosshatch(.3mm, .4*cyan+.1*blue+.5*red));

defaultpen(linewidth(0.3pt));
defaultpen(fontsize(8pt));


int type=0; // 0 -- W3(W,W2), 1 -- W(phase2w)

if(type == 0)
  defaultfilename = "W3W_W2";
if(type == 1)
  defaultfilename = "W3_phase";

//string[] ampsW0 = {"0.0001","0.0002","0.0003","0.0004","0.0005","0.0006","0.00065","0.0007"};

picture pic, pic_plasma_r, pic_plasma_z, pic_plasma_axis, pic_plasma_acc, pic_src;
picture pic_w3dynamic0, pic_w3dynamic0_;
picture pic_w3dynamic1, pic_w3dynamic1_;
picture pic_w3dynamic2, pic_w3dynamic2_;
picture pic_w3dynamic3, pic_w3dynamic3_;
picture pic_w3dynamic4, pic_w3dynamic4_;

if(type==0) {
	/*
  
  //plotw2wrange(pic, "0.0002", "0.0001:1.2:2.8 0.0002:1.2:2.7 0.0003:1.1:2.7 0.0004:1.0:2.5 0.0005:0.8:2.4 0.0006:0.7:2.2 0.00065:0.6:2.1", .8*cyan+.1*blue);
  
  //plotw2wrange(pic, "0.0003", "0.0001:0.8:2.4 0.0002:0.8:2.4 0.0003:0.7:2.3 0.0004:0.6:2.2 0.0005:0.5:2.0 0.0006:0.3:1.9 0.00065:0.2:1.9", blue);

  //plotw2wrange(pic, "0.0004", "0.0001:0.3:1.9 0.0002:0.2:1.8 0.0003:0.2:1.8 0.0004:0.1:1.7 0.0005:3.1:1.5 0.0006:2.9:1.4", .5 * green);
  
  //plotw2wrange(pic, "0.0005", "0.0001:1.3:2.8 0.0002:1.2:2.7 0.0003:1.2:2.8 0.0004:1.1:2.6 0.0005:0.9:2.3", red);

  //plotw(pic, "", "0.00005 0.000075 0.0001 0.000125 0.00015 0.0002 0.0003 0.0004 0.0005 0.0006 0.00065 0.0007");
  
  //plotw(pic, "", "0.0001 0.0002 0.0003 0.0004 0.0005 0.0006 0.0007 0.0008 0.0009 0.0011", "_airDensity=0.0137_tunExp=3", dashed);
  
  
  //plotw(pic, "0.0002", "0.0001:2.8 0.0002:2.8 0.0003:2.7 0.0004:2.1 0.0005:1.4 0.0006:1.4 0.0007:1.5 0.0008:1.5", "_airDensity=0.0137_tunExp=3", dashed+cyan);
  
  

  //plotPlasma(pic_plasma_z, pic_plasma_r, pic_plasma_axis, pic_plasma_acc, "", "0.0001 0.0002 0.0003 0.0004 0.0005 0.0006 0.0007 0.0008 0.0009 0.0011" , "_airDensity=0.0137_tunExp=3");
  
  //plotPlasma(pic_plasma_z, pic_plasma_r, pic_plasma_axis, pic_plasma_acc, "0.0002", "0.0001:2.8 0.0002:2.8 0.0003:2.7 0.0004:2.1 0.0005:1.4 0.0006:1.4 0.0007:1.5 0.0008:1.5" , "_airDensity=0.0137_tunExp=3", cyan);
  
  //plotPlasma(pic_plasma_z, pic_plasma_r, pic_plasma_axis, pic_plasma_acc, "0.0002", "0.0001:1.2:2.8 0.0002:1.2:2.8 0.0003:1.2:2.7 0.0004:1.0:2.6 0.00045:0.3:2.1 0.0005:0.0:1.4 0.0006:3.0:1.4 0.00065:3.0:1.4 0.0007:3.0:1.5 0.0008:3.0:1.5 0.0009:3.0:1.5 0.001:3.0:1.5" , "_airDensity=0.0137_tunExp=3", .8*cyan+.1*blue+dashed);


  
  plotw2wrange(pic, "0.00005", "0.00005:min:max 0.000075:min:max 0.0001:min:max 0.00013:min:max 0.00015:min:max 0.00017:min:max 0.000185:min:max 0.0002:min:max 0.000225:min:max 0.00025:min:max 0.0003:min:max" , "_airDensity=0.0122", "NEW_harm_", .8*blue+.7*red);

//NEW_harm_Nt=2048_TAU=70_T=500_


  //plotw2wrange(pic, "0.0002", "0.0001:1.2:2.8 0.0002:1.2:2.8 0.0003:1.2:2.7 0.0004:1.0:2.6 0.00045:0.3:2.1 0.0005:0.0:1.4 0.0006:3.0:1.4 0.00065:3.0:1.4 0.0007:3.0:1.5 0.0008:3.0:1.5 0.0009:3.0:1.5 0.001:3.0:1.5" , "_airDensity=0.0137_tunExp=3", .8*cyan+.1*blue);

  //plotPlasma(pic_plasma_z, pic_plasma_r, pic_plasma_axis, pic_plasma_acc, "", "0.0001 0.0002 0.0003 0.0004 0.0005 0.0006 0.0007 0.0008 0.0009 0.001" , "_airDensity=0.0137_tunExp=3", orange);

  //plotw(pic, "" ,"0.0001 0.0002 0.0003 0.0004 0.00045 0.0005 0.0006 0.00065 0.0007 0.0008 0.0009 0.001", "_airDensity=0.0137_tunExp=3", dashed+orange);
 
  plotw("" ,"0.00005 0.000065 0.000075 0.000085 0.0001 0.00011 0.00013 0.00015 0.00017 0.000185 0.0002 0.000225 0.00025 0.0003", "_airDensity=0.0122", "NEW_harm_", dashed+purple);
  
  
  plotw("pic, " ,"0.00005 0.000065 0.000075 0.000085 0.0001 0.00011 0.00013 0.00015 0.00017 0.000185 0.0002 0.000225 0.00025 0.0003", "_airDensity=0.0122", "NEW_harm_Nt=2048_TAU=70_T=500_", dashed+cyan);
  
  plotw(pic, "" ,"0.00005 0.000065 0.000075 0.000085 0.0001 0.00011 0.00013 0.00015 0.00017 0.000185 0.0002 0.000225 0.00025 0.0003", "", "NEW_harm_", black+dotted);

  write("----------------------------");

  //plotPlasma(pic_plasma_z, pic_plasma_r, pic_plasma_axis, pic_plasma_acc, "_ampW2=0.00005_phase2w=max", "0.00005 0.000075 0.0001 0.00013 0.00015 0.00017 0.000185 0.0002 0.000225 0.00025 0.0003" , "_airDensity=0.0122", "NEW_harm_", .8*blue+.7*red);
  //plotPlasma(pic_plasma_z, pic_plasma_r, pic_plasma_axis, pic_plasma_acc, "_ampW2=0.00005_phase2w=min", "0.00005 0.000075 0.0001 0.00013 0.00015 0.00017 0.000185 0.0002 0.000225 0.00025 0.0003" , "_airDensity=0.0122", "NEW_harm_", orange);
  
  //plotSRC(pic_src, "", "0.00005 0.000065 0.000075 0.000085 0.0001 0.00013 0.00015 0.00017 0.000185 0.0002 0.000225 0.00025 0.0003" , "_airDensity=0.0122", "NEW_harm_", "src_2w2w_w", .5*green+dashed);


  plotSRC(pic_src, "", "0.00005 0.000065 0.000075 0.000085 0.0001 0.00013 0.00015 0.00017 0.000185 0.0002 0.000225 0.00025 0.0003" , "_airDensity=0.0122", "NEW_harm_", "src_pw", .7*magenta);

  plotSRC(pic_src, "", "0.00005 0.000065 0.000075 0.000085 0.0001 0.00013 0.00015 0.00017 0.000185 0.0002 0.000225 0.00025 0.0003" , "_airDensity=0.0122", "NEW_harm_Nt=2048_TAU=70_T=500_", "src_pw", .7*magenta+dashed);

  plotSRC(pic_src, "", "0.00005 0.000065 0.000075 0.000085 0.0001 0.00013 0.00015 0.00017 0.000185 0.0002 0.000225 0.00025 0.0003" , "_airDensity=0.0122", "NEW_harm_", "_src_www", .5*green);

  plotSRC(pic_src, "", "0.00005 0.000065 0.000075 0.000085 0.0001 0.00013 0.00015 0.00017 0.000185 0.0002 0.000225 0.00025 0.0003" , "_airDensity=0.0122", "NEW_harm_Nt=2048_TAU=70_T=500_", "_src_www", .5*green+dashed);

  plotPlasma(pic_plasma_z, pic_plasma_r, pic_plasma_axis, pic_plasma_acc, "", "0.00005 0.000065 0.000075 0.000085 0.0001 0.00013 0.00015 0.00017 0.000185 0.0002 0.000225 0.00025 0.0003" , "_airDensity=0.0122", "NEW_harm_", purple);
  
  plotPlasma(pic_plasma_z, pic_plasma_r, pic_plasma_axis, pic_plasma_acc, "", "0.00005 0.000065 0.000075 0.000085 0.0001 0.00013 0.00015 0.00017 0.000185 0.0002 0.000225 0.00025 0.0003" , "_airDensity=0.0122", "NEW_harm_Nt=2048_TAU=70_T=500_", cyan);
  */



/*
	lastFile=92;
  
  plotPlasma(pic_plasma_z, pic_plasma_r, pic_plasma_axis, pic_plasma_acc, "", "0.00005 0.000065 0.000075 0.000085 0.0001 0.00013 0.00015 0.00017 0.000185 0.0002 0.000225 0.00025 0.0003" , "_airDensity=0.0122", "NEW_harm_Nt=2048_TAU=70_T=500_", cyan);

  plotw(pic, "" ,"0.00005 0.000065 0.000075 0.000085 0.0001 0.00011 0.00013 0.00015 0.00017 0.000185 0.0002 0.000225 0.00025 0.0003", "_airDensity=0.0122", "NEW_harm_Nt=2048_TAU=70_T=500_", dashed+cyan);

	lastFile=0;
  plotPlasma(pic_plasma_z, pic_plasma_r, pic_plasma_axis, pic_plasma_acc, "", "0.00005 0.000065 0.000075 0.000085 0.0001 0.00013 0.00015 0.00017 0.000185 0.0002 0.000225 0.00025 0.0003" , "_airDensity=0.0122", "SINGLE_STEP_harm_Nt=2048_TAU=70_T=500_", purple);

  plotSRC(pic_src, "", "0.00005 0.000065 0.000075 0.000085 0.0001 0.00013 0.00015 0.00017 0.000185 0.0002 0.000225 0.00025 0.0003" , "_airDensity=0.0122", "SINGLE_STEP_harm_Nt=2048_TAU=70_T=500_", "src_pw", .7*magenta+dashed);

  plotSRC(pic_src, "", "0.00005 0.000065 0.000075 0.000085 0.0001 0.00013 0.00015 0.00017 0.000185 0.0002 0.000225 0.00025 0.0003" , "_airDensity=0.0122", "SINGLE_STEP_harm_Nt=2048_TAU=70_T=500_", "_src_www", .5*green+dashed);
*/








/*
	plotSRC(pic_src, "", "0.00005 0.000065 0.000075 0.000085 0.0001 0.00013 0.00015 0.00017 0.000185 0.0002 0.000225 0.00025 0.0003" , "_airDensity=0.0122", "SINGLE_STEP_harm_Nt=2048_TAU=70_T=500_", "src_pw", .7*magenta);
  plotSRC(pic_src, "", "0.00005 0.000065 0.000075 0.000085 0.0001 0.00013 0.00015 0.00017 0.000185 0.0002 0.000225 0.00025 0.0003" , "_airDensity=0.0122", "SINGLE_STEP_harm_Nt=2048_TAU=70_T=500_", "_src_www", .5*green);

  plotSRC(pic_src, "", "0.00005 0.000065 0.000075 0.000085 0.0001 0.00013 0.00015 0.00017 0.000185 0.0002 0.000225 0.00025 0.0003" , "_airDensity=0.0122", "SINGLE_STEP_harm_Nt=2048_TAU=70_T=500_Kerr=0.00754_", "src_pw", .7*magenta+dashed);
  plotSRC(pic_src, "", "0.00005 0.000065 0.000075 0.000085 0.0001 0.00013 0.00015 0.00017 0.000185 0.0002 0.000225 0.00025 0.0003" , "_airDensity=0.0122", "SINGLE_STEP_harm_Nt=2048_TAU=70_T=500_Kerr=0.00754_", "_src_www", .5*green+dashed);
*/

//  plotw2wrange("0.000025", "0.00005:min:max 0.000075:min:max 0.0001:min:max 0.00013:min:max 0.00015:min:max 0.00017:min:max 0.000185:min:max 0.0002:min:max 0.000225:min:max 0.00025:min:max 0.0003:min:max" , "_Kerr=0.00754_airDensity=0.0122", "NEW_harm_", .8*blue+.7*red);

//  plotw2wrange("0.0000125", "0.00005:min:max 0.000075:min:max 0.0001:min:max 0.00013:min:max 0.00015:min:max 0.00017:min:max 0.000185:min:max 0.0002:min:max 0.000225:min:max 0.00025:min:max 0.0003:min:max" , "_Kerr=0.00754_airDensity=0.0122", "NEW_harm_", .8*blue+.7*red);

//  plotw2wrange("0.00005", "0.00005:min:max 0.000075:min:max 0.0001:min:max 0.00013:min:max 0.00015:min:max 0.00017:min:max 0.000185:min:max 0.0002:min:max 0.000225:min:max 0.00025:min:max 0.0003:min:max" , "_Kerr=0.017_airDensity=0.0122", "NEW_harm_", .4*green+.7*red);

//  plotw2wrange(pic, "0.00005", "0.00005:min:max 0.000075:min:max 0.0001:min:max 0.00013:min:max 0.00015:min:max 0.00017:min:max 0.000185:min:max 0.0002:min:max 0.000225:min:max 0.00025:min:max 0.0003:min:max" , "_Kerr=0.00754_airDensity=0.0122", "NEW_harm_", .8*blue+.7*red);

	bool annotate = false;

  plotw2wrange(pic, "0.00005", "0.00005:min:max 0.000075:min:max 0.0001:min:max 0.00013:min:max 0.00017:min:max 0.0002:min:max 0.00025:min:max 0.0003:min:max" , "_Kerr=0.00754_airDensity=0.0122", "KNEW_harm_", .8*red, outputFile="4w.dat", plotDiff=false, annotate=annotate);

  plotw2wrange(pic, "0.00005", "0.00005:min:max 0.000075:min:max 0.0001:min:max 0.00013:min:max 0.00017:min:max 0.0002:min:max 0.00025:min:max 0.0003:min:max" , "_Kerr=0.00754_airDensity=0.0122", "KNEW_harm_", .65*blue+.6*red, outputFile="4w-w.dat", annotate=annotate);


  plotw2wrange(pic, "0.00005", "0.00005:min:max 0.000075:min:max 0.0001:min:max 0.00013:min:max 0.00017:min:max 0.0002:min:max 0.00025:min:max 0.0003:min:max" , "_Kerr=0.00754_airDensity=0", "KNEW_harm_", .3*blue+.7*green, plotDiff=false, annotate=annotate);

  plotw2wrange(pic, "0.00005", "0.00005:min:max 0.000075:min:max 0.0001:min:max 0.00013:min:max 0.00017:min:max 0.0002:min:max 0.00025:min:max 0.0003:min:max" , "_Kerr=0_airDensity=0.0122", "KNEW_harm_", .8*blue, plotDiff=false, annotate=annotate);
  
//  plotw2wrange(pic, "0.000025", "0.00005:min:max 0.000075:min:max 0.0001:min:max 0.00013:min:max 0.00015:min:max 0.00017:min:max 0.000185:min:max 0.0002:min:max 0.000225:min:max 0.00025:min:max 0.0003:min:max" , "_Kerr=0.00754_airDensity=0.0122", "NEW_harm_", .8*blue+.7*red);

  //plotw2wrange(pic, "0.00005", "0.00005:min:max 0.000075:min:max 0.0001:min:max 0.00013:min:max 0.00015:min:max 0.00017:min:max 0.000185:min:max 0.0002:min:max 0.000225:min:max 0.00025:min:max 0.0003:min:max" , "_airDensity=0.0122", "NEW_harm_", .8*blue+.7*green);

//  plotw2wrange(pic, "0.00005", "0.00005:min:max 0.000075:min:max 0.0001:min:max 0.00013:min:max 0.00015:min:max 0.00017:min:max 0.000185:min:max 0.0002:min:max 0.000225:min:max 0.00025:min:max 0.0003:min:max" , "_Kerr=0.0377_airDensity=0.0122", "NEW_check_harm_", .1*blue+.8*green);

  //plotPlasma(pic_plasma_z, pic_plasma_r, pic_plasma_axis, pic_plasma_acc, "", "0.00005 0.000065 0.000075 0.000085 0.0001 0.00013 0.00015 0.00017 0.000185 0.0002 0.000225 0.00025 0.0003" , "_airDensity=0.0122", "NEW_harm_", .7*green);

	//plotPlasma(pic_plasma_z, pic_plasma_r, pic_plasma_axis, pic_plasma_acc, "", "0.00005 0.000065 0.000075 0.000085 0.0001 0.00013 0.00015 0.00017 0.000185 0.0002 0.000225 0.00025 0.0003" , "_Kerr=0_airDensity=0.0122", "NEW_harm_", blue);

  //plotw(pic, "" ,"0.00005 0.000065 0.000075 0.000085 0.0001 0.00011 0.00013 0.00015 0.00017 0.000185 0.0002 0.000225 0.00025 0.0003", "_Kerr=0.017_airDensity=0.0122", "NEW_harm_", .7*green+opacity(0.5));
  //plotw(pic, "" ,"0.00005 0.000065 0.000075 0.000085 0.0001 0.00011 0.00013 0.00015 0.00017 0.000185 0.0002 0.000225 0.00025 0.0003", "_Kerr=0.0377_airDensity=0.0122", "NEW_check_harm_", .7*blue+opacity(0.5));

  plotw(pic, "" ,"0.00005 0.000065 0.000075 0.000085 0.0001 0.00011 0.00013 0.00015 0.00017 0.000185 0.0002 0.000225 0.00025 0.0003", "_Kerr=0.00754_airDensity=0.0122_aberrations=1", "ABERR_harm_", .3*green+.6*red, outputFile="ABERR_www.dat", annotate=annotate);
  
  plotw(pic, "" ,"0.00005 0.000065 0.000075 0.000085 0.0001 0.00011 0.00013 0.00015 0.00017 0.000185 0.0002 0.000225 0.00025 0.0003", 
  "_Kerr=0.00754_airDensity=0.0122", "KNEW_harm_", .8*red, outputFile="www.dat", annotate=annotate);
  
  plotw(pic, "" ,"0.00005 0.000065 0.000075 0.000085 0.0001 0.00011 0.00013 0.00015 0.00017 0.000185 0.0002 0.000225 0.00025 0.0003", "_Kerr=0.00754_airDensity=0.0122", "NEW_harm_", .8*red+dashed, annotate=annotate);
  plotw(pic, "" ,"0.00005 0.000065 0.000075 0.000085 0.0001 0.00011 0.00013 0.00015 0.00017 0.000185 0.0002 0.000225 0.00025 0.0003", "_Kerr=0_airDensity=0.0122", "NEW_harm_", blue, annotate=annotate);
  //plotw(pic, "" ,"0.00005 0.000065 0.000075 0.000085 0.0001 0.00011 0.00013 0.00015 0.00017 0.000185 0.0002 0.000225 0.00025 0.0003", "", "NEW_harm_", red);
  plotw(pic, "" ,"0.00005 0.000065 0.000075 0.000085 0.0001 0.00011 0.00013 0.00015 0.00017 0.000185 0.0002 0.000225 0.00025 0.0003", "_Kerr=0.00754", "NEW_harm_", .7*green+dashed, outputFile="www_no_plasma.dat", annotate=annotate);
  plotw(pic, "" ,"0.00005 0.000065 0.000075 0.000085 0.0001 0.00011 0.00013 0.00015 0.00017 0.000185 0.0002 0.000225 0.00025 0.0003", "_Kerr=0.00754", "NEW_harm_", .7*green+dotted, find_max = true, annotate=annotate);

/*
	plot_w3dynamic(pic_w3dynamic0, "NEW_harm_ampW0=0.000065_airDensity=0.0122_", .7*green);
	plot_w3dynamic(pic_w3dynamic0, "NEW_harm_ampW0=0.000065_", red, true);

	plot_w3dynamic(pic_w3dynamic1, "NEW_harm_ampW0=0.0001_airDensity=0.0122_", .7*green);
	plot_w3dynamic(pic_w3dynamic1, "NEW_harm_ampW0=0.0001_", red, true);

	plot_w3dynamic(pic_w3dynamic2, "NEW_harm_ampW0=0.00013_airDensity=0.0122_", .7*green);
	plot_w3dynamic(pic_w3dynamic2, "NEW_harm_ampW0=0.00013_", red, true);

	plot_w3dynamic(pic_w3dynamic3, "NEW_harm_ampW0=0.000185_airDensity=0.0122_", .7*green);
	plot_w3dynamic(pic_w3dynamic3, "NEW_harm_ampW0=0.000185_", red, true);

	plot_w3dynamic(pic_w3dynamic4, "NEW_harm_ampW0=0.00025_airDensity=0.0122_", .7*green);
	plot_w3dynamic(pic_w3dynamic4, "NEW_harm_ampW0=0.00025_", red, true);
*/
	plot_w3dynamic(pic_w3dynamic0_, "NEW_harm_ampW0=0.000065_Kerr=0.00754_airDensity=0.0122_", .7*green);
	plot_w3dynamic(pic_w3dynamic0_, "NEW_harm_ampW0=0.000065_Kerr=0.00754_", red, true);

	plot_w3dynamic(pic_w3dynamic1_, "NEW_harm_ampW0=0.0001_Kerr=0.00754_airDensity=0.0122_", .7*green);
	plot_w3dynamic(pic_w3dynamic1_, "NEW_harm_ampW0=0.0001_Kerr=0.00754_", red, true);

	plot_w3dynamic(pic_w3dynamic2_, "NEW_harm_ampW0=0.00013_Kerr=0.00754_airDensity=0.0122_", .7*green);
	plot_w3dynamic(pic_w3dynamic2_, "NEW_harm_ampW0=0.00013_Kerr=0.00754_", red, true);

	plot_w3dynamic(pic_w3dynamic3_, "NEW_harm_ampW0=0.000185_Kerr=0.00754_airDensity=0.0122_", .7*green);
	plot_w3dynamic(pic_w3dynamic3_, "NEW_harm_ampW0=0.000185_Kerr=0.00754_", red, true);

	plot_w3dynamic(pic_w3dynamic4_, "NEW_harm_ampW0=0.00025_Kerr=0.00754_airDensity=0.0122_", .7*green);
	plot_w3dynamic(pic_w3dynamic4_, "NEW_harm_ampW0=0.00025_Kerr=0.00754_", red, true);

  //string[] amps = {"0.00005", "0.000075", "0.0001", "0.00013", "0.00015", "0.00017", "0.000185", "0.0002", "0.000225", "0.00025", "0.0003"};
  string[] amps = {"0.00013", "0.00015", "0.00017", "0.000185", "0.0002", "0.000225", "0.00025", "0.0003"};
  real bot = point(pic, SW).y;
  real top = point(pic, NE).y;
  for(string a : amps) {
    descr desc = read_descr("NEW_harm_"+"ampW0="+a+"_Kerr=0.00754_airDensity=0.0122"+"_/descr.txt");
    real ampW0_focal = desc.ampW * desc.r_0/(desc.dw*.5);
		real v = log10((ampW0_focal/27.49*Ea_Vcm)^2);
		draw(pic,(v, bot)--(v, top), gray+dashed+opacity(0.333));
		label(pic, rotate(90)*("$A_\omega=$"+a), (v,bot), N, darkgrey, UnFill());
	}
	
	//add margins
	real margin = 0.025;
	pair pic_dim = point(pic,NE)-point(pic,SW);
	pair pic_origin = point(pic,SW);
	draw(pic, shift(pic_origin - pic_dim*margin)*scale(pic_dim.x * (1+2*margin), pic_dim.y * (1+2*margin))*unitsquare);
}
if(type==1) {
  string postfix="";
  
  string ampW2="0.0002";
  postfix = "_airDensity=0.0137_tunExp=3";
  plotw2wphase(pic, "0.0001", ampW2, "11-13 27-29", postfix, cyan);
  plotw2wphase(pic, "0.0002", ampW2, "11-13 26-29", postfix, blue);
  plotw2wphase(pic, "0.0003", ampW2, "10-14 26-28", postfix, 0.7*blue+.3* green);
  plotw2wphase(pic, "0.0004", ampW2, "9-11 24-27", postfix, .5*green);
  plotw2wphase(pic, "0.00045", ampW2, "0-9 11 12 16-28", postfix, .5*green+0.3*red);
  plotw2wphase(pic, "0.0005", ampW2, "0-2 7-19 24-31", postfix, red*0.7+0.3*green);
  plotw2wphase(pic, "0.0006", ampW2, "0-2 5-15 21-31", postfix, red);
  plotw2wphase(pic, "0.00065", ampW2, "0 1 6 12-16 18 21 24 28-31", postfix, orange);
  plotw2wphase(pic, "0.0007", ampW2, "0 4 8 12 14-16 20 24 28-31", postfix, black);
  plotw2wphase(pic, "0.0008", ampW2, "0 4 8 14-16 24 29-31", postfix, gray);
  plotw2wphase(pic, "0.0009", ampW2, "0 8 14-16 24 29-31", postfix, blue);
  plotw2wphase(pic, "0.001", ampW2, "0 8 14-16 24 29-31", postfix, red);
  
/*  
  string ampW2="0.0002";
  plotw2wphase(pic, "0.0001", ampW2, "7-13 23-29", cyan);
  plotw2wphase(pic, "0.0002", ampW2, "7-13 23-28", blue);
  plotw2wphase(pic, "0.0003", ampW2, "6-12 22-28", 0.7*blue+.3* green);
  plotw2wphase(pic, "0.0004", ampW2, "5-12 21-26", .5*green);
  plotw2wphase(pic, "0.0005", ampW2, "4-9 19-25", red*0.7+0.3*green);
  plotw2wphase(pic, "0.0006", ampW2, "2-8 18-23", red);
  plotw2wphase(pic, "0.00065", ampW2, "1-7 18-23", orange);
*/
/*
  string ampW2="0.0003";
  plotw2wphase(pic, "0.0001", ampW2, "2-4 7-9 17-20 22-25", cyan);
  plotw2wphase(pic, "0.0002", ampW2, "2-4 7-9 16-19 22-25", blue);
  plotw2wphase(pic, "0.0003", ampW2, "1-3 5-8 16-19 22-25", 0.7*blue+.3* green);
  plotw2wphase(pic, "0.0004", ampW2, "0-1 5-7 15-18 21-23", .5*green);
  plotw2wphase(pic, "0.0005", ampW2, "0-31", red*0.7+0.3*green);
  plotw2wphase(pic, "0.0006", ampW2, "0-6 17-23", red);
  plotw2wphase(pic, "0.00065", ampW2, "0-31", orange);
*/
/*
  string ampW2="0.0004";
  plotw2wphase(pic, "0.0001", ampW2, "2-4 16-23", cyan);
  plotw2wphase(pic, "0.0002", ampW2, "0-5 14-21", blue);
  plotw2wphase(pic, "0.0003", ampW2, "0-4 13-20 30-31", 0.7*blue+.3* green);
  plotw2wphase(pic, "0.0004", ampW2, "0-2 10 14-21 30-31", .5*green);
  plotw2wphase(pic, "0.0005", ampW2, "0-1 6-21 29-31", red*0.7+0.3*green);
  plotw2wphase(pic, "0.0006", ampW2, "0-18 23-31", red);
*/
/*  
  string ampW2="0.0005";
  plotw2wphase(pic, "0.0001", ampW2, "11-14 27-30", cyan);
  plotw2wphase(pic, "0.0002", ampW2, "11-14 26-29", blue);
  plotw2wphase(pic, "0.0003", ampW2, "9-15 26-30", 0.7*blue+.3* green);
  plotw2wphase(pic, "0.0004", ampW2, "7-14 23-30", .5*green);
  plotw2wphase(pic, "0.0005", ampW2, "0-31", red*0.7+0.3*green);
*/
  defaultfilename+="_W2="+ampW2+postfix;
}



if(type==0) {
  scale(pic_plasma_axis, Log, Log);
  xaxis(pic_plasma_axis, "$I$ [$\mathrm{W}/\mathrm{cm}^2$]", BottomTop, LeftTicks);
  yaxis(pic_plasma_axis, "$n$ [$\mathrm{cm}^{-3}$]", LeftRight, RightTicks);
  size(pic_plasma_axis, 4.5cm, 4.9cm, point(pic_plasma_axis, SW), point(pic_plasma_axis, NE));

  scale(pic_plasma_acc, Log, Log);
  xaxis(pic_plasma_acc, "$I$ [$\mathrm{W}/\mathrm{cm}^2$]", BottomTop, LeftTicks);
  yaxis(pic_plasma_acc, "$n$ [$\mathrm{cm}^{-1}$]", LeftRight, RightTicks);
  size(pic_plasma_acc, 4.5cm, 4.9cm, point(pic_plasma_acc, SW), point(pic_plasma_acc, NE));

  scale(pic_src, Log, Log);
  xaxis(pic_src, "$I$ [$\mathrm{W}/\mathrm{cm}^2$]", BottomTop, LeftTicks);
  yaxis(pic_src, "$\mathrm{SRC}$", LeftRight, RightTicks);
  size(pic_src, 4.5cm, 4.9cm, point(pic_src, SW), point(pic_src, NE));

  scale(pic, Log, Log);
  xaxis(pic, "$I$ [$\mathrm{W}/\mathrm{cm}^2$]", BottomTop, LeftTicks);
  yaxis(pic, "$W_{3\omega}$", LeftRight, RightTicks);
  size(pic, 17cm, 13cm, point(pic, SW), point(pic, NE));

  xaxis(pic_plasma_z, "$z$ [cm]", BottomTop, LeftTicks);
  yaxis(pic_plasma_z, "$n$ [$\mathrm{cm}^{-3}$]", LeftRight, RightTicks);
  size(pic_plasma_z, 7.5cm, 5cm, point(pic_plasma_z, SW), point(pic_plasma_z, NE));

  xaxis(pic_plasma_r, "$r$ [cm]", BottomTop, LeftTicks);
  yaxis(pic_plasma_r, "$n$ [$\mathrm{cm}^{-3}$]", LeftRight, RightTicks);
  size(pic_plasma_r, 7.5cm, 5cm, point(pic_plasma_r, SW), point(pic_plasma_r, NE));

	void scale_dynamic_pic(picture pic_dyn, bool tcks = false) {
		ylimits(pic_dyn, 0, point(pic_dyn, NE).y*1.03);
		xaxis(pic_dyn, tcks ? "$z$ [$cm$]" : "", BottomTop, tcks ? LeftTicks : LeftTicks("$$"));
		yaxis(pic_dyn, "$W_{3\omega}$", LeftRight, RightTicks);
		size(pic_dyn, 4.7cm, 2.5cm, point(pic_dyn, SW), point(pic_dyn, NE));
	}	

	scale_dynamic_pic(pic_w3dynamic0, true);
	scale_dynamic_pic(pic_w3dynamic1);
	scale_dynamic_pic(pic_w3dynamic2);
	scale_dynamic_pic(pic_w3dynamic3);
	scale_dynamic_pic(pic_w3dynamic4);
	
	
	scale_dynamic_pic(pic_w3dynamic0_, true);
	scale_dynamic_pic(pic_w3dynamic1_);
	scale_dynamic_pic(pic_w3dynamic2_);
	scale_dynamic_pic(pic_w3dynamic3_);
	scale_dynamic_pic(pic_w3dynamic4_);

}
if(type==1) {
  //ylimits(pic, 0);
  xlimits(pic, 0, 3.1);
  scale(pic, Linear, Log);
  xaxis(pic, "$\varphi$ [rad]", BottomTop, LeftTicks);
  yaxis(pic, "$W_{3\omega}$", LeftRight, RightTicks);
  size(pic, 17cm, 13cm, point(pic, SW), point(pic, NE));
}

void myaddpic(picture p, pair pos=(.0, .0)) {
  p = shift(-point(p,SW))*p;
  add(p.fit(), pos);
}

myaddpic(pic_plasma_axis, (0cm,14.2cm));

myaddpic(pic_plasma_acc, (6.1cm,14.2cm));

myaddpic(pic_src, (12.2cm,14.2cm));

myaddpic(pic);

myaddpic(pic_w3dynamic0, (18.4cm, 0cm));
myaddpic(pic_w3dynamic1, (18.4cm, 2.5cm));
myaddpic(pic_w3dynamic2, (18.4cm, 5cm));
myaddpic(pic_w3dynamic3, (18.4cm, 7.5cm));
myaddpic(pic_w3dynamic4, (18.4cm, 10cm));

myaddpic(pic_w3dynamic0_, (24.2cm, 0cm));
myaddpic(pic_w3dynamic1_, (24.2cm, 2.5cm));
myaddpic(pic_w3dynamic2_, (24.2cm, 5cm));
myaddpic(pic_w3dynamic3_, (24.2cm, 7.5cm));
myaddpic(pic_w3dynamic4_, (24.2cm, 10cm));


myaddpic(pic_plasma_z, (0cm,-6cm));

myaddpic(pic_plasma_r, (9.5cm,-6cm));

write("writing output to "+defaultfilename);
