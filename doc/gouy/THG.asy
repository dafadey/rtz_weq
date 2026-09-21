import graph;

real phase(real z) {
	return -pi*tanh(z);
}

real env(real z) {
	return exp(-.8*z^2);
}

int N = 512;
real T=250;
real tau=50;

real omega = 1;

real FG(real t, real z) {
	return exp(-((t-T*.5)/tau)^2)*sin(omega*t+phase(z)) * env(z);
}

real TG(real t, real z) {
	return exp(-((t-.5*T)/tau)^2)*sin(3*omega*t+phase(z)) * env(z);
}

real[] res = new real[N];
for(int i=0;i<N;++i)
	res[i] = .0;


guide g;
real dz = 0.03;
real total=0;
for(real z=-3; z<3; z+=0.03) {
	real r=0;
	real dt=.5;
	for(real t=0;t<T;t+=dt) {
		r+=FG(t,z)^3 * TG(t,z) * dt;
	}
	total+=r*dz;
	g=g--(z,r);
}
write(total);
picture p;
draw(p,g);
xaxis(p, "$z$", BottomTop, LeftTicks);
yaxis(p, "$\Psi$", LeftRight, RightTicks);
size(p, 7cm, 5cm, point(p, SW), point(p, NE));
add(p.fit());
