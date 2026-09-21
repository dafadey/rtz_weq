import graph;
import patterns;
import descr;
import W3W_tools;
import PRA;

picture pic;

struct cap_item {
	pen p;
	string cap;
	path mrk;
	bool area;
	void operator init(pen p, string s, path mrk = nullpath, bool area=false) {
		this.p = p;
		this.cap = s;
		this.mrk = mrk;
		this.area = area;
	}
};

cap_item[] captions = {/*0*/cap_item(bichroma_pen, "two-color", diamond, area=true),
											 /*1*/cap_item(www_pen, "single-color", box),
											 /*2*/cap_item(aberr_pen, "single-color aberrations", triangle),
											 /*3*/cap_item(no_plasma_pen, "single-color only $\chi^{(3)}$", triangleup),
											 /*4*/cap_item(no_kerr_pen, "single-color\nonly plasma", coin),
											 /*5*/cap_item(no_kerr_pen, "two-color\nonly plasma", coin, area=true),
											 /*6*/cap_item(no_plasma_pen, "two-color only $\chi^{(3)}$", triangleup, area=true)};

int[] reorder = {0, 1, 5, 4, 6, 3};

string pth0 = "KNEW_harm_ampW0=0.00005_ampW2=0.00005_phase2w=max_Kerr=0.00754_airDensity=0.0122_/";
descr desc = read_descr(pth0+"/descr.txt");
read_iterations(pth0);
real W = joules(get_w_energy(pth0, 0));
real intensity = getFocalAmp(desc)^2;
real intensityToEnergy = W / intensity;

real W2 = joules(get_w2_energy(pth0, 0));

outDatum[] datum = 
plotw(pic, "" ,"0.00005 0.000065 0.000075 0.000085 0.0001 0.00011 0.00013 0.00015 0.00017 0.000185 0.0002 0.000225 0.00025 0.0003", 
"_Kerr=0.00754_airDensity=0.0122", "KNEW_harm_", captions[1].p, outputFile="www.dat", annotate=false, mrk=captions[1].mrk);

//plotw(pic, "" ,"0.00005 0.000065 0.000075 0.000085 0.0001 0.00011 0.00013 0.00015 0.00017 0.000185 0.0002 0.000225 0.00025 0.0003", "_Kerr=0.00754_airDensity=0.0122_aberrations=1", "ABERR_harm_", captions[2].p, outputFile="ABERR_www.dat", annotate=false, mrk=captions[2].mrk);

outDatum[] datum_onlyChi_SC = 
plotw(pic, "" ,"0.00005 0.000065 0.000075 0.000085 0.0001 0.00011 0.00013 0.00015 0.00017 0.000185 0.0002 0.000225 0.00025 0.0003", "_Kerr=0.00754", "NEW_harm_", captions[3].p, annotate=false, mrk=captions[3].mrk);
real SCpow = (datum_onlyChi_SC[5].y-datum_onlyChi_SC[4].y)/(datum_onlyChi_SC[5].x-datum_onlyChi_SC[4].x);
write("XXX : "+string(SCpow));
label(pic, "$W_\omega^{4.9}$", (datum_onlyChi_SC[5].x, datum_onlyChi_SC[5].y), E, captions[3].p);

plotw(pic, "" ,"0.00005 0.000065 0.000075 0.000085 0.0001 0.00011 0.00013 0.00015 0.00017 0.000185 0.0002 0.000225 0.00025 0.0003", "_Kerr=0_airDensity=0.0122", "NEW_harm_", captions[4].p, annotate=false, mrk=captions[4].mrk);

//plotw2wrange(pic, "0.00008", "0.00005:min:max 0.000075:min:max 0.0001:min:max 0.00013:min:max 0.00015:min:max 0.00017:min:max 0.000185:min:max 0.0002:min:max 0.000225:min:max 0.00025:min:max 0.0003:min:max" , "_Kerr=0.00754_airDensity=0.0122", "KNEW_harm_", captions[0].p, outputFile="4w-w.dat", annotate=false, mrk=captions[0].mrk);

plotw2wrange(pic, "0.00005", "0.00005:min:max 0.000075:min:max 0.0001:min:max 0.00013:min:max 0.00017:min:max 0.0002:min:max 0.00025:min:max 0.0003:min:max" , "_timeshift2w=max_Kerr=0.00754_airDensity=0.0122", "TIMESHIFT_KNEW_harm_", captions[0].p, outputFile="4w-w.dat", annotate=false, mrk=captions[0].mrk, plotDiff=false);

//plotw2wrange(pic, "0.00005", "0.00005:min:max 0.000075:min:max 0.0001:min:max 0.00013:min:max 0.00015:min:max 0.00017:min:max 0.000185:min:max 0.0002:min:max 0.000225:min:max 0.00025:min:max 0.0003:min:max" , "_Kerr=0.00754_airDensity=0.0122", "KNEW_harm_", captions[0].p, outputFile="4w-w.dat", annotate=false, mrk=captions[0].mrk, plotDiff=false);

plotw2wrange(pic, "0.00005", "0.00005:min:max 0.000075:min:max 0.0001:min:max 0.00013:min:max 0.00015:min:max 0.00017:min:max 0.000185:min:max 0.0002:min:max 0.000225:min:max 0.00025:min:max 0.0003:min:max" , "_Kerr=0_airDensity=0.0122", "KNEW_harm_", captions[4].p, outputFile="4w-w.dat", annotate=false, mrk=captions[4].mrk, plotDiff=false);

outDatum[] datum_onlyChi_TC =
plotw2wrange(pic, "0.00005", "0.00005:min:max 0.000075:min:max 0.0001:min:max 0.00013:min:max 0.00015:min:max 0.00017:min:max 0.000185:min:max 0.0002:min:max 0.000225:min:max 0.00025:min:max 0.0003:min:max" , "_Kerr=0.00754_airDensity=0", "KNEW_harm_", captions[3].p, outputFile="4w-w.dat", annotate=false, mrk=captions[3].mrk, plotDiff=false);
real TCpowLow = (datum_onlyChi_TC[1].y-datum_onlyChi_TC[0].y)/(datum_onlyChi_TC[1].x-datum_onlyChi_TC[0].x);
real TCpowHi = (datum_onlyChi_TC[10].y-datum_onlyChi_TC[9].y)/(datum_onlyChi_TC[10].x-datum_onlyChi_TC[9].x);
real TCpowHi1 = (datum_onlyChi_TC[9].y-datum_onlyChi_TC[8].y)/(datum_onlyChi_TC[9].x-datum_onlyChi_TC[8].x);
real TCpowHi2 = (datum_onlyChi_TC[8].y-datum_onlyChi_TC[7].y)/(datum_onlyChi_TC[8].x-datum_onlyChi_TC[7].x);
real TCpowHi3 = (datum_onlyChi_TC[7].y-datum_onlyChi_TC[6].y)/(datum_onlyChi_TC[7].x-datum_onlyChi_TC[6].x);
real TCpowHi4 = (datum_onlyChi_TC[6].y-datum_onlyChi_TC[5].y)/(datum_onlyChi_TC[6].x-datum_onlyChi_TC[5].x);
real TCpowHi5 = (datum_onlyChi_TC[5].y-datum_onlyChi_TC[4].y)/(datum_onlyChi_TC[5].x-datum_onlyChi_TC[4].x);
real TCpowHi6 = (datum_onlyChi_TC[4].y-datum_onlyChi_TC[3].y)/(datum_onlyChi_TC[4].x-datum_onlyChi_TC[3].x);
real TCpowHi7 = (datum_onlyChi_TC[3].y-datum_onlyChi_TC[2].y)/(datum_onlyChi_TC[3].x-datum_onlyChi_TC[2].x);
real TCpowHi8 = (datum_onlyChi_TC[2].y-datum_onlyChi_TC[1].y)/(datum_onlyChi_TC[2].x-datum_onlyChi_TC[1].x);
write("XXX : "+string(TCpowLow));
write("XXX : "+string(TCpowHi));
write("XXX : "+string(TCpowHi1));
write("XXX : "+string(TCpowHi2));
write("XXX : "+string(TCpowHi3));
write("XXX : "+string(TCpowHi4));
write("XXX : "+string(TCpowHi5));
write("XXX : "+string(TCpowHi6));
write("XXX : "+string(TCpowHi7));
write("XXX : "+string(TCpowHi8));
label(pic, "$W_\omega^{0.9}$", (datum_onlyChi_TC[1].x, datum_onlyChi_TC[1].y), S, captions[3].p);
label(pic, "$W_\omega^{2.4}$", (datum_onlyChi_TC[9].x, datum_onlyChi_TC[9].y), (-1,0), captions[3].p);



scale(pic, Log, Log);
real xmin = point(pic, SW).x;
real xmax = point(pic, NE).x;
real xspan = xmax - xmin;
real ymin = point(pic, SW).y;
real ymax = point(pic, NE).y;
real yspan = ymax - ymin;
real xmargin = .031;
real ymargin = .022;
xlimits(pic, 10^(xmin - xspan*xmargin), 10^(xmax + xspan*xmargin));
ylimits(pic, 1.3e-4/*10^(ymin - yspan*margin)*/, 10^(ymax + yspan*ymargin));

intensityToEnergy *= 1e3; // let it be mJ non J
xaxis(pic, "Estimated intensity in vacuum ($\mathrm{W}/\mathrm{cm}^2$)", BottomTop, LeftTicks(Size=1mm, size=0.5mm), p=linewidth(PRAaxislinewidth));
yaxis(pic, shift(4.05pt,0) * rotate(90) * "Third-harmonic energy (nJ)", LeftRight, RightTicks(Size=1mm, size=0.5mm), p=linewidth(PRAaxislinewidth));
/*
picture secXax = secondaryX(pic, new void(picture p) {
																		scale(p, Log, Log);
																		xlimits(p, 10^(xmin - xspan*xmargin)*intensityToEnergy, 10^(xmax + xspan*xmargin)*intensityToEnergy);
																		ylimits(p, 1.3e-4, 10^(ymax + yspan*ymargin));
																		xaxis(p, shift(0,3pt)*"Fundamental harmonic energy ($\mathrm{mJ}$)", Bottom, LeftTicks(Size=1mm, size=0.5mm));
																	});

add(pic, secXax);
*/
{
	real labelsY = point(pic,SW).y - 3*yspan*ymargin;
	for(int i=0;i<variants.length;++i) {
		string v = variants[i];

		for(outDatum d : datum)
		{
			if(v==d.ampW0) {
				//draw(pic, (d.x, d.y)--(d.x, ymax + yspan*ymargin), gray+linetype(new real[]{2., 3.}));
				//draw(pic, (d.x, ymax + yspan*ymargin), marker(rotate(180) * pointer, solid, FillDraw()));
				draw(pic, (d.x, ymax + yspan*ymargin), marker(coin, solid, FillDraw()));
				draw(pic, (d.x, log10(1.3e-4)), marker(coin, solid, FillDraw()));
				write("XXX "+variantNames[i]+" : "+string(10^d.x/10^14)+" x 10^14");
				label(pic, shift(0,7pt) * variantNames[i], (d.x, ymax - 1.31*yspan*ymargin), S);
				//label(pic, shift(0,7pt) * variantNames[i], (d.x, labelsY), S);
			}
		}
	}
}

size(pic, 7.41cm, 6.3cm, point(pic, SW), point(pic, NE));
pic = shift(-point(pic, SW)) * pic;

add(pic.fit());

real linelength = .7cm;
pair legendstart = (5.83cm, 2.63cm);

{
	int i=0;
	pair pos=legendstart;
	for(; i<reorder.length; ++i) {
		cap_item ci = captions[reorder[i]];
		string[] caplines = split(ci.cap, "\n");
		pair linepos = pos-((caplines.length-1)/2*.25cm, (caplines.length-1)/2*.33cm);
		if(ci.area)
			fill(shift(linepos)*scale(linelength, .17cm)*shift(-1.,-.5)*unitsquare, ci.p+opacity(.22));
		draw(linepos--(linepos+(-linelength,0)), ci.p);
		draw((linepos-.5*(linelength,0)), marker(ci.mrk, ci.p+solid, Fill(ci.p)));
		for(int j=0;j<caplines.length;++j) {
			label(caplines[j], pos-((caplines.length-1)/2*.25cm,0), E);
			pos+=(0, -.33cm);
		}
		pos -= (caplines.length*.25cm,0);
	}
}

//label("$W_{2\omega}="+format("%.2g", true, W2*1e3)+"$ (mJ)", (.5cm, 5.8cm), E);
//label("$\omega$ duration by I/2 $="+format("%.2g", true, desc.TAU*t0*10^15*4/2.66*acos(2*(1/sqrt(2)-.5)))+"$ (fs)", (.5cm, 5.8cm-11pt), E);
//label("$2\omega$ duration by I/2 $="+format("%.2g", true, desc.TAU*t0*10^15*4/2.66*acos(2*(1/sqrt(sqrt(2))-.5)))+"$ (fs)", (.5cm, 5.8cm-22pt), E);

write((currentpicture.max()-currentpicture.min())/1cm);
