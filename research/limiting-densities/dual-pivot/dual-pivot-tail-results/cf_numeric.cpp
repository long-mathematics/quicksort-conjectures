// Exploratory floating-point characteristic-function iteration.
// Quadrature, interpolation, finite iteration and Fourier errors are not
// enclosed. This program is not a certificate of density log-concavity.
#include <complex>
#include <vector>
#include <fstream>
#include <iostream>
#include <cmath>
#include <array>
#include <algorithm>
using C=std::complex<double>;
struct Q { double d[3],w,b; };
struct Node { int st[3]; double c[3][6]; C phase; };
C interp(const std::vector<C>&p, int st, const double*c) {C z=0.; for(int k=0;k<6;k++){int j=st+k; z+=c[k]*(j<0?std::conj(p[-j]):p[j]);} return z;}
int main(int argc,char**argv){
 if(argc!=7){std::cerr<<"quadrature N dt iterations output threads\n";return 1;}
 std::ifstream inp(argv[1]);int nq;inp>>nq;std::vector<Q>q(nq);double mu=0.,b2=0.,rho=0.;for(auto&a:q){inp>>a.d[0]>>a.d[1]>>a.d[2]>>a.w>>a.b;mu+=a.w*a.b;}
 for(auto&a:q){a.b-=mu;b2+=a.w*a.b*a.b;for(double d:a.d)rho+=a.w*d*d;}
 double var=b2/(1-rho); int n=atoi(argv[2]),its=atoi(argv[4]);double dt=atof(argv[3]); int nth=atoi(argv[6]);
 std::vector<Node>nodes((size_t)n*nq);
 #pragma omp parallel for num_threads(nth)
 for(int j=0;j<n;j++){for(int k=0;k<nq;k++){auto &z=nodes[(size_t)j*nq+k];for(int a=0;a<3;a++){double xx=j*q[k].d[a];int st=std::min((int)floor(xx)-2,n-6);z.st[a]=st;double r=xx-st;for(int p=0;p<6;p++){double c=1;for(int l=0;l<6;l++)if(l!=p)c*=(r-l)/(p-l);z.c[a][p]=c;}}z.phase=q[k].w*exp(C(0,dt*j*q[k].b));}}
 std::vector<C>p(n),out(n);for(int j=0;j<n;j++)p[j]=exp(-.5*var*pow(j*dt,2));
 std::cerr<<"quadrature mean correction "<<mu<<" var "<<var<<" rho "<<rho<<"\n";
 for(int r=0;r<its;r++){
 #pragma omp parallel for num_threads(nth)
 for(int j=1;j<n;j++){C sum=0.;for(int k=0;k<nq;k++){auto&z=nodes[(size_t)j*nq+k];C value=z.phase;for(int a=0;a<3;a++)value*=interp(p,z.st[a],z.c[a]);sum+=value;}out[j]=sum;}
 out[0]=1.;double change=0;for(int j=0;j<n;j++)change=std::max(change,abs(out[j]-p[j]));p.swap(out);if(r%5==0||r==its-1)std::cerr<<"iteration "<<r+1<<" change "<<change<<"\n";
 }
 std::ofstream f(argv[5]);f.precision(17);for(int j=0;j<n;j++)f<<j*dt<<" "<<p[j].real()<<" "<<p[j].imag()<<"\n";
}
