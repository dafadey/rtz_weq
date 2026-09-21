import descr;

real c = 2.99792458 * 1.e8; //m/s
real k0=80553.65779; // cm^-1
real x0 = 1. / (2.^.5 * k0);
real t0 = 1. / k0 / (c * 100.);
real z0 = 2. / k0;
real dz = .5*z0;
real n0 = 1.83485883*10.^21;
real e0 = 8.8541878188 * 1.e-12; // F/m
real Ea_Vcm = 5.14e9;

int[] iterations;

real joules(real energy) { // recalculates energy in nondimensionless units to joules
	return e0 * (Ea_Vcm * 100.)^2. * (x0/100.)^2. * c * t0 * energy;
}

//updates iterations and tells if data path has iterations.txt
bool read_iterations(string data_path) {
	iterations.delete();
	//try to open iterations.txt
	string filename = data_path+"/iterations.txt";
  file inf = input(filename, check = false).word();
  if(!error(inf)) { // file exists read iterations from there
		iterations = inf;
		close(inf);
		iterations.cyclic = true;
		return true;
	} else { // file does not exist build iterations from pics/res/energy*.dat
		int i=0;
		while(true) {
			filename = data_path+"/pics/res/"+"field_energy"+number(i)+".dat";
			file infe = input(filename, check = false);
			if(error(infe))
				break;
			else
				close(infe);
			iterations.push(i);
			++i;
		}
		iterations.cyclic = true;
		return false;
	}
}

void read_point(real[][] data, string filename) {
  file inf = input(filename).line();
  string[] raw = inf;
  close(inf);
  //write(raw);
  string[] sinput = split(raw[4], '\t');
  real[] input;
  for(string v : sinput)
    input.push((real) v);
  data.push(input);
}

real get_w_energy(string data_path, int current = -1) // -1 means whole energy
{
	write("get_w_energy current=", current);
  write("data_path=\"" + data_path + "\"");
  write("itearations[current]=", iterations[current]);
	string filename = data_path+"/pics/res/"+"field_energy"+number(iterations[current])+".dat";
  write("reading file "+filename);
  real[][] data;
  read_point(data, filename);

  return data[0][0];
}

real get_w2_energy(string data_path, int current = -1) // -1 means whole energy
{
	write("get_w2_energy current=", current);
  write("data_path=\"" + data_path + "\"");
  write("itearations[current]=", iterations[current]);
	string filename = data_path+"/pics/res/"+"field_energy"+number(iterations[current])+".dat";
  write("reading file "+filename);
  real[][] data;
  read_point(data, filename);

  return data[0][1];
}

real get_w3_energy(string data_path, int current = -1) // -1 means whole energy
{
	write("get_w3_energy current=", current);
  write("data_path=\"" + data_path + "\"");
  write("itearations[current]=", iterations[current]);
	string filename = data_path+"/pics/res/"+"field_energy"+number(iterations[current])+".dat";
  write("reading file "+filename);
  real[][] data;
  read_point(data, filename);
  filename = data_path+"/pics/res/"+"field_energy"+number(iterations[0])+".dat";
  //write("reading file "+filename);
  real[][] data0;
  read_point(data0, filename);

  return joules(data[0][2] - data0[0][2])*1.e9;
}

real get_w3_max_energy(string data_path) // -1 means whole energy
{
	write("get_w3_max_energy");
  write("data_path=\"" + data_path + "\"");

  string filename = data_path+"/pics/res/"+"field_energy"+number(iterations[0])+".dat";
  //write("reading file "+filename);
  real[][] data0;
  read_point(data0, filename);

	real v=0;
	for(int i=0; i<iterations.length;++i) {
		string filename = data_path+"/pics/res/"+"field_energy"+number(iterations[i])+".dat";
		write("reading file "+filename);
		real[][] data;
		read_point(data, filename);
		v = max(v, data[0][2] - data0[0][2]);
	}

  return joules(v) * 1e9;
}

real[][] read_1ddata(string filename) {
  file inf = input(filename).line();
  string[] raw = inf;
  close(inf);
  //write(raw);
  int n = (int) raw[2];
  int items_count = (int) split(raw[1], '\t')[1];
  real[][] data;
  for(int i = 0; i < n; ++i) {
    string[] sitems = split(raw[i+4], '\t');
    real[] items;
    for(int j = 0; j < sitems.length; ++j)
      items.push((real) sitems[j]);
    data.push(items);
  }
  return data;
}

pair[][] read_2dcomplexdata(string filename) {
  file inf = input(filename).line();
  string[] raw = inf;
  close(inf);
  //write(raw);
  pair[][] res;
  int lineid=0;
	while(true) {
		int n = (int) split(raw[lineid], '\t')[1];
		lineid += 1;
		pair[] data;
		for(int i = 0; i < n; ++i) {
			string[] sitems = split(raw[lineid], '\t');
			lineid += 1;
			data.push(((real) sitems[0], (real) sitems[1]));
		}
		res.push(data);
		if(lineid == raw.length)
			break;
	}
  return res;
}


real[][] get_plasma(string path) {
  real[][] res;
  for(int i=0; i<iterations.length; ++i) {
    real[][] data = read_1ddata(path+"/pics/res/plasma"+number(iterations[i])+".dat");
    real[] slice = new real[data.length];
    for(int j=0; j<slice.length; ++j)
      slice[j] = data[j][0];
    res.push(slice);
  }
  return res;
}

real[] get_src(string path, string postfix) {
  real[] res;
  int istart = floor(iterations[-1]*.45);
  int iend = floor(iterations[-1]*.55);
  int i0=0; while(iterations[i0] < istart) i0+=1;
  int i1=0; while(iterations[i1] < iend) i1+=1;
  
	descr desc = read_descr(path+"/descr.txt");
  for(int i=i0; i<=i1; ++i) {
		pair[][] data = read_2dcomplexdata(path+"/pics/res/"+"src"+number(iterations[i])+postfix+".dat");
		//write("read cplx data ",i);

		real energy = .0;
		for(int xx=0; xx<data.length; ++xx) {
			real r = xx;
			real DT = desc.T / data[xx].length;
			real au_factor = 0.41 / 2.42e-2;
			real dt_au = DT * au_factor / desc.airDensity^2; // dt in au
			for(int tt=0; tt<data[xx].length; ++tt)
				energy += .5 * abs(data[xx][tt])^2 * dt_au;// * 2. * pi * (3/8+xx) * (desc.dr * x0)^2;
			break;
		}
    res.push(energy);
  }
  return res;
}

real mylog_10_base = -11;

real mylog10(real x)
{
  return x > 10^mylog_10_base ? log10(x) : mylog_10_base;
}

void plotw2w(picture pic, string ampW2, string[] phases2w, string[] ampsW0, string postfix = "", string prefix="", pen color = defaultpen) {
  guide gw2;
  if(phases2w.length != ampsW0.length)
    return;
  int n = phases2w.length;
  for(int i=0; i< n; ++i) {
    string ampW0 =  ampsW0[i];
    string phase2w =  phases2w[i];
    string pth = "ampW0="+ampW0+"_ampW2="+ampW2+"_phase2w="+phase2w+postfix+"_";
		read_iterations(pth);
    real v = get_w3_energy(pth);
    descr desc = read_descr(pth+"/descr.txt");
    read_iterations(pth);
    real ampW0_focal = (real) ampW0 * desc.r_0/(desc.dw*.5);
    gw2 = gw2 -- (log10((ampW0_focal/27.49*Ea_Vcm)^2), log10(v+1e-17));
  }
  draw(pic, gw2, color);
  dot(pic, gw2, color);
}

struct outDatum {
	string ampW0;
	real x;
	real y;
	void operator init(string amp, real x, real y) {
		this.ampW0 = amp;
		this.x = x;
		this.y = y;
	}
};

real getFocalAmp(descr desc) {
	return  desc.ampW * desc.r_0 / (desc.dw * .5) / 27.49 * Ea_Vcm;
}

outDatum[] plotw2wrange(picture pic, string ampW2, string config, string postfix="", string prefix="", pen color = defaultpen, string outputFile="", bool annotate=true, path mrk = nullpath, bool plotDiff=true, bool efficiency=false) { //config="0.0005:0.3:2.2 ..." eg ampW:phaseMin:phaseMax
  outDatum[] res;
  string[] items = split(config, ' ');
  real [][] ampW0MinAvgMax;
  for(string item : items) {
    string[] tokens = split(item, ':');
    string ampW0 = tokens[0];
    string phase2wMin = tokens[1];
    string phase2wMax = tokens[2];
    
    real vwww = 0;
    if(plotDiff)
    {
			string pth_www = prefix+"ampW0="+ampW0+postfix+"_";
			read_iterations(pth_www);
			vwww = get_w3_energy(pth_www);
		}
    string pth_2w_min = prefix+"ampW0="+ampW0+"_ampW2="+ampW2+"_phase2w="+phase2wMin+postfix+"_";
    read_iterations(pth_2w_min);
    real vmin = get_w3_energy(pth_2w_min);
    string pth_2w_max = prefix+"ampW0="+ampW0+"_ampW2="+ampW2+"_phase2w="+phase2wMax+postfix+"_";
    read_iterations(pth_2w_max);
    real vmax = get_w3_energy(pth_2w_max);

    descr desc = read_descr(prefix+"ampW0="+ampW0+"_ampW2="+ampW2+"_phase2w="+phase2wMax+postfix+"_/descr.txt");
    
    if(efficiency) {
			real ew = get_w_energy(pth_2w_max);
			vmin /= ew;
			vmax /= ew;
			vwww /= ew;
		}
    
    real [] data = {getFocalAmp(desc), vmin - vwww, .5 * (vmin + vmax) - vwww, vmax - vwww};
    res.push(outDatum(tokens[0], log10(data[0]^2), mylog10(data[2])));
    ampW0MinAvgMax.push(data);
  }
  
  int n = ampW0MinAvgMax.length;

  if(outputFile!="") {
		file outf = output(outputFile);
		write(outf, "Focal Intensity [W/cm^2], W_THG", endl);
		for(int i=0; i < n; ++i)
			write(outf, string(ampW0MinAvgMax[i][0]^2)+", "+string(ampW0MinAvgMax[i][1]), endl);
	}
  
  guide gw2;
  for(int i=0; i < n; ++i) {
    gw2 = gw2 -- (log10(((real)ampW0MinAvgMax[i][0])^2), mylog10(ampW0MinAvgMax[i][1]));
  }
  for(int i=n-1; i >= 0; --i) {
    gw2 = gw2 -- (log10(((real)ampW0MinAvgMax[i][0])^2), mylog10(ampW0MinAvgMax[i][3]));
  }
  gw2 = gw2 -- cycle;
  pair[] points;
  guide gavg;
  for(int i=0; i < n; ++i) {
    pair pt = (log10(((real)ampW0MinAvgMax[i][0])^2), mylog10(ampW0MinAvgMax[i][2]));
    points.push(pt);
    gavg = gavg -- pt;
  }
  fill(pic, gw2, color+opacity(.22));
  if(mrk == nullpath) {
		dot(pic, gw2, color);
		draw(pic, gavg, color, marker(scale(0.5mm)*rotate(45)*shift(-.5,-.5)*unitsquare, color+solid, FillDraw(color)));
		dot(pic, gavg, color);
	} else
		draw(pic, gavg, color, marker(mrk, color+solid, FillDraw(color)));
		
  if(annotate) {
		for(int i=0;i<points.length-1;++i) {
			pair d = points[i+1] - points[i];
			pair avg = .5 * (points[i+1] + points[i]);
			label(pic, string(d.y/d.x,3), avg, color+fontsize(7pt));//, UnFill);
		}
		
		//make a label
		string lbl = "$A_{2\omega}$="+ampW2;
		string[] par = split(postfix, '_');
		for(string p : par)
		{
			write("------>"+p);
			string[] tokens = split(p, '=');
			write(tokens);
			if(tokens[0] == "Kerr")
				lbl+=" $K$="+tokens[1];
			if(tokens[0] == "airDensity")
				lbl+=" $n_0$="+tokens[1];
		}
		label(pic, lbl, points[0], W);
	}
	return res;
}

outDatum[] plotw(picture pic, string ampW2="", string ampsW0s, string postfix="", string prefix="", pen color = defaultpen, string outputFile="", bool annotate = true, path mrk = nullpath, bool find_max = false, bool plotDiff=true, bool efficiency=false)
{
	outDatum[] res;
  string[] ampsW0 = split(ampsW0s, ' ');
  guide gw0;
  pair[] points;
  real[][] datum;
  for(int i=0; i< ampsW0.length; ++i) {
    string item =  ampsW0[i];
    string[] tokens = split(item, ':');
    real v;
    string pth;
    if(tokens.length==1) { // w
      pth = prefix+"ampW0="+tokens[0]+postfix+"_";
			read_iterations(pth);
			v = find_max ? get_w3_max_energy(pth) : get_w3_energy(pth);
    } else { // 2w
      pth = prefix+"ampW0="+tokens[0]+"_ampW2="+ampW2+"_phase2w="+tokens[1]+postfix+"_";
      read_iterations(pth);
      real e2w = find_max ? get_w3_max_energy(pth) : get_w3_energy(pth);
      
      string pthwww = prefix+"ampW0="+tokens[0]+postfix+"_";
      read_iterations(pthwww);
      real ewww = find_max ? get_w3_max_energy(pthwww) : get_w3_energy(pthwww);
      
      v = e2w - (plotDiff ? ewww : .0);
    }
    descr desc = read_descr(prefix+"ampW0="+tokens[0]+postfix+"_/descr.txt");

		if(efficiency) {
			real ew = get_w_energy(pth);
			v /= ew;
		}
		
    real ampW0_focal = desc.ampW * desc.r_0/(desc.dw*.5);
		datum.push(new real[] {getFocalAmp(desc)^2, v});
		if((efficiency ? v * getFocalAmp(desc)^2 : v)>.3e-3) {
			points.push((log10(getFocalAmp(desc)^2), log10(v)));
			gw0 = gw0 -- (log10(getFocalAmp(desc)^2), log10(v));
			res.push(outDatum(tokens[0], log10(getFocalAmp(desc)^2), log10(v+1e-17)));
		}
  }
  
  if(outputFile!="") {
		file outf = output(outputFile);
		write(outf, "Focal Intensity [W/cm^2], W_THG", endl);
		for(int i=0; i < datum.length; ++i)
			write(outf, string(datum[i][0])+", "+string(datum[i][1]), endl);
	}  
  
  if(mrk == nullpath) {
		draw(pic, gw0, color, marker(scale(0.5mm)*rotate(45)*shift(-.5,-.5)*unitsquare, color+solid, FillDraw(color)));
		dot(pic, gw0, color);
	} else
		draw(pic, gw0, color, marker(mrk, color+solid, FillDraw(color)));

  if(annotate) {
		for(int i=0;i<points.length-1;++i) {
			pair d = points[i+1] - points[i];
			pair avg = .5 * (points[i+1] + points[i]);
			label(pic, string(d.y/d.x,3), avg, color+fontsize(7pt));//, UnFill);
		}

  //make a label  
		string lbl;
		string[] par = split(postfix, '_');
		for(string p : par)
		{
			string[] tokens = split(p, '=');
			if(tokens[0] == "Kerr")
				lbl+=" $K$="+tokens[1];
			if(tokens[0] == "airDensity")
				lbl+=" $n_0$="+tokens[1];
		}
		label(pic, lbl, points[0], W);
	}
	return res;
}

real getMax(string pth) {
	bool hasIter = read_iterations(pth);
	descr desc = read_descr(pth+"/descr.txt");
	real vmax = 0;
	for(int iterId=0; iterId < iterations.length-1; ++iterId) {
		real v = get_w3_energy(pth, iterId);
		vmax = v > vmax ? v : vmax;
	}
	return vmax;
}

void plot_w3dynamic(picture pic_, string pth, pen p, bool lbl = false, real z_start=0, real z_end=0, real norm=1, real[][] zv) {
	write("plot_w3dynamic at " + pth);
	bool hasIter = read_iterations(pth);
	descr desc = read_descr(pth+"/descr.txt");
	real dz = desc.dz * z0 * (hasIter ? 1 : desc.save_interval);
	real z_shift = desc.z_shift * z0;
	guide g;
	for(int iterId=0; iterId < iterations.length-1; ++iterId) {
		real v = get_w3_energy(pth, iterId);
		real z = z_shift + dz * iterations[iterId+1];
		if(z_end > z_start && (z > z_end || z < z_start))
			continue;
		write((z, v));
		g = g--(z, v/norm);
		write("XXX " +string(z)+" : " +string(v));
		zv.push(new real[] {z, v});
	}

  real aw_focal = desc.ampW * desc.r_0/(desc.dw*.5);// lens: (real) tokens[0];
  real I_Wcm2 = (aw_focal/27.49*Ea_Vcm)^2; 

	draw(pic_, g, p);
	if(lbl)
		label(pic_, "$"+string(I_Wcm2, 3)+"$ $\mathrm{W}/\mathrm{cm}^2$", (point(pic_, NW).x, point(pic_, NW).y*1.3), SE);
	write("plot w3 dynamic is done");
}

void plot_w3w2dynamicRange(picture pic_, string pth_min, string pth_max, pen p, bool lbl = false, real z_start=0, real z_end=0, real factor=1, real norm=1, real[][] zv) {
	write("plot_w3dynamic at " + pth_min);
	bool hasIter = read_iterations(pth_min);
	descr desc = read_descr(pth_min+"/descr.txt");
	real dz = desc.dz * z0 * (hasIter ? 1 : desc.save_interval);
	real z_shift = desc.z_shift * z0;
	guide g;
	for(int iterId=1; iterId < iterations.length-1; ++iterId) {
		real v1_min = get_w3_energy(pth_min, iterId)*factor/norm;
		real v1_max = get_w3_energy(pth_max, iterId)*factor/norm;
		real v0_min = get_w3_energy(pth_min, iterId-1)*factor/norm;
		real v0_max = get_w3_energy(pth_max, iterId-1)*factor/norm;
		real z1 = z_shift + dz * iterations[iterId+1];
		real z0 = z_shift + dz * iterations[iterId];
		if(z_end > z_start && (z1 > z_end || z1 < z_start) && (z0 > z_end || z0 < z_start))
			continue;
	  fill(pic_, ((z0, v0_min)--(z1, v1_min)--(z1, v1_max)--(z0, v0_max)--cycle), p + opacity(.22));
		zv.push(new real[] {z0, v0_min/factor, v0_max/factor});
	}

	write("plot w3 dynamic is done");
}


void plotPlasma(picture pic_plasma_z, picture pic_plasma_r, picture pic_plasma_axis, picture pic_plasma_acc, string ampW2, string config, string postfix="", string prefix="", pen color = defaultpen) {
  string[] items = split(config, ' ');

  guide g_plasma_axis;
  guide g_plasma_amount;

  for(string item : items) {
    string[] tokens = split(item, ':');
    string pth="";
    if(tokens.length==1) // w
      pth = prefix+"ampW0="+tokens[0]+ampW2+postfix+"_";
    else // 2w
      pth = prefix+"ampW0="+tokens[0]+"_ampW2="+ampW2+"_phase2w="+tokens[1]+postfix+"_";
    read_iterations(pth);
    descr desc = read_descr(pth+"/descr.txt");
    write("plotting plasma from "+pth);
    real[][] p = get_plasma(pth);
    real max_amount = .0;
    int zimax=0;
    for(int zi = 0; zi < p.length; ++zi) {
      real amount = .0;
      for(int ri = 0; ri < p[zi].length; ++ri)
        amount += p[zi][ri] * 2. * pi * (3/8+ri) * (desc.dr * x0)^2;
      if(amount > max_amount) {
        max_amount = amount;
        zimax = zi;
      }
    }
    
    guide g_plasma_z;
    guide g_plasma_r;

    real zmin=10^10;
    real zmax=-zmin;
    for(int zi=0;zi<p.length;++zi)
    {
      real z = desc.z_shift + desc.dz * zi * desc.save_interval;
      zmin = min(zmin, z);
      zmax = max(zmax, z);
      g_plasma_z = g_plasma_z -- (z*z0, p[zi][0]*n0);
    }
    draw(pic_plasma_z, g_plasma_z, color);
    draw(pic_plasma_z, shift(0, desc.airDensity * n0) * ((zmin*z0, .0)--(zmax*z0, .0)), color+dashed);

    real rmax=0;
    real p_amount=0;
    for(int ri=0;ri<p[zimax].length/8;++ri)
    {
      real r = ri * desc.dr;
      rmax = max(rmax, r);
      g_plasma_r = g_plasma_r -- (r * x0, p[zimax][ri]*n0);
      p_amount += r * p[zimax][ri] * desc.dr * 2. * pi;
    }
    draw(pic_plasma_r, g_plasma_r, color);
    draw(pic_plasma_r, shift(0, desc.airDensity * n0) * ((.0, .0)--(rmax*x0, .0)), color+dashed);
        
    real aw_focal = desc.ampW * desc.r_0/(desc.dw*.5);// lens: (real) tokens[0];
    g_plasma_axis = g_plasma_axis -- (log10((aw_focal/27.49*Ea_Vcm)^2), log10(p[zimax][0]*n0)); 
    g_plasma_amount = g_plasma_amount -- (log10((aw_focal/27.49*Ea_Vcm)^2), log10(p_amount*n0/*/2.2e4*/)); 
  }
  draw(pic_plasma_axis, g_plasma_axis, color);
  draw(pic_plasma_acc, g_plasma_amount, color+dashed);
}


void plotSRC(picture pic_src, string ampW2, string config, string postfix="", string prefix="", string src_type, pen color = defaultpen) {
  string[] items = split(config, ' ');

  guide g_src;
  
  for(string item : items) {
    string[] tokens = split(item, ':');
    string pth="";
    if(tokens.length==1) // w
      pth = prefix+"ampW0="+tokens[0]+ampW2+postfix+"_";
    else // 2w
      pth = prefix+"ampW0="+tokens[0]+"_ampW2="+ampW2+"_phase2w="+tokens[1]+postfix+"_";
    read_iterations(pth);
    descr desc = read_descr(pth+"/descr.txt");
    write("plotting src from "+pth);
    real[] p = get_src(pth, src_type);
    real max_p = .0;
    int zimax=0;
    for(int zi = 0; zi < p.length; ++zi) {
      real amount = .0;
      if(p[zi] > max_p) {
        max_p = p[zi];
        zimax = zi;
      }
    }
    
    real aw_focal = desc.ampW * desc.r_0/(desc.dw*.5);// lens: (real) tokens[0];
    g_src = g_src -- (log10((aw_focal/27.49*Ea_Vcm)^2), log10(p[zimax])); 
  }
  draw(pic_src, g_src, color);
}

int[][] getItemsFromRangesString(string ranges_string) {
  int[][] res;
  
  int[] irange;
  /*
  if(ranges_string=="") {
    for(int i = 0; i < phases2w.length; ++i)
      irange.push(i);
    res.push(irange);
    return res;
  }
  */
  string[] ranges = split(ranges_string, ' ');
  for(string range : ranges) {
    string[] items = split(range, '-');
    if(items.length==2) {
      if(irange.length != 0) {
        res.push(copy(irange));
        irange.delete();
      }
      for(int i = (int) items[0]; i <= (int) items[1]; ++i) {
        irange.push(i);
      }
      res.push(copy(irange));
      irange.delete();
    }
    else {
      int i = (int)items[0];
      if(irange.length==0 || i == irange[irange.length-1]+1)
        irange.push(i);
      else {
        res.push(copy(irange));
        irange.delete();
        irange.push(i);
      }
    }
  }
  if(irange.length!=0)
    res.push(irange);
  write("RANGES:");
  write(res);
  return res;
}


/*
string[] phases2w = {"0.0", "0.1", "0.2", "0.3", "0.4", "0.5", "0.6", "0.7", "0.8", "0.9",
                     "1.0", "1.1", "1.2", "1.3", "1.4", "1.5", "1.6", "1.7", "1.8", "1.9",
                     "2.0", "2.1", "2.2", "2.3", "2.4", "2.5", "2.6", "2.7", "2.8", "2.9",
                     "3.0", "3.1"};
*/

void plotw2wphase(picture pic, string ampW0, string ampW2, string ranges="", string postfix="", string prefix="", pen color = defaultpen) {
/*
  int[][] items_collections = getItemsFromRangesString(ranges);
  real maxW3=0;
  int imaxW3=0;
  real minW3=1e11;
  int iminW3=0;
  for(int[] items : items_collections) {
    guide g;
    for(int i : items) {
      real phase = (real) phases2w[i];
      string pth = prefix+"ampW0="+ampW0+"_ampW2="+ampW2+"_phase2w="+phases2w[i]+postfix+"_";
      read_iterations(pth);
      real v = get_w3_energy(pth);
      if(v>maxW3) {
        maxW3=v;
        imaxW3=i;
      }
      if(v<minW3) {
        minW3=v;
        iminW3=i;
      }
      g = g -- (phase, log10(v));
    }
    draw(pic, g, color, marker(scale(0.5mm)*rotate(45)*shift(-.5,-.5)*unitsquare, color, FillDraw(color)));
    //dot(pic, g, color);    
  
  }
  picture picmax;
  draw(picmax, scale(.7mm)*unitcircle, color);
  label(picmax, rotate(45) * shift(.7mm+8pt,0) * phases2w[imaxW3], color);
  add(pic, picmax.fit(), ((real)phases2w[imaxW3], log10(maxW3)));
  picture picmin;
  draw(picmin, scale(.7mm)*unitcircle, color);
  label(picmin, rotate(-45) * shift(.7mm+8pt,0) * phases2w[iminW3], color);
  add(pic, picmin.fit(), ((real)phases2w[iminW3], log10(minW3)));
  */
}
