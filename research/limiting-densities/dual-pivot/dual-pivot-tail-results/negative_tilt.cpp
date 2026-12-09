// Exploratory floating-point transform iteration. This is NOT a certificate.
#include <vector>
#include <fstream>
#include <iostream>
#include <cmath>
#include <array>
#include <algorithm>
struct Q { double d[3],w,b; };
struct Node { int st[3]; double c[3][6]; };
double interp(const std::vector<double>&p,int st,const double*c){
 double z=0.;for(int k=0;k<6;k++)z+=c[k]*p[st+k];return z;
}
int main(int argc,char**argv){
 if(argc!=7){std::cerr<<"quadrature N ds iterations output threads\n";return 1;}
 std::ifstream inp(argv[1]);int nq;inp>>nq;std::vector<Q>q(nq);
 double eb=0,b2=0,rho=0,m3=0,rho3=0,cross=0;
 for(auto&a:q){inp>>a.d[0]>>a.d[1]>>a.d[2]>>a.w>>a.b;eb+=a.w*a.b;}
 for(auto&a:q){a.b-=eb;b2+=a.w*a.b*a.b;m3-=a.w*a.b*a.b*a.b;
  for(double d:a.d){rho+=a.w*d*d;rho3+=a.w*d*d*d;cross-=a.w*a.b*d*d;}}
 double var=b2/(1-rho);m3=(m3+3*var*cross)/(1-rho3);
 int n=atoi(argv[2]),its=atoi(argv[4]),nth=atoi(argv[6]);double ds=atof(argv[3]);
 std::vector<Node>nodes((size_t)n*nq);
 #pragma omp parallel for num_threads(nth)
 for(int j=0;j<n;j++)for(int k=0;k<nq;k++){auto&z=nodes[(size_t)j*nq+k];
  for(int a=0;a<3;a++){double xx=j*q[k].d[a];int st=std::max(0,std::min((int)floor(xx)-2,n-6));
   z.st[a]=st;double r=xx-st;for(int p=0;p<6;p++){double c=1;
    for(int l=0;l<6;l++)if(l!=p)c*=(r-l)/(p-l);z.c[a][p]=c;}}}
 std::array<std::vector<double>,4>p,out;
 for(int a=0;a<4;a++){p[a].resize(n);out[a].resize(n);}
 // A centered analytic initial approximation with the predicted large-s
 // shape; its choice is only a speed improvement for this exploratory run.
 const double c=.4069046277478, linear=-.54, correction=.04;
 for(int j=0;j<n;j++){double s=j*ds,u=1+s;
  p[0][j]=c*s*log(u)+linear*s+.5*log(u)+correction*s/u;
  p[1][j]=c*(log(u)+s/u)+linear+.5/u+correction/(u*u);
  p[2][j]=c/u+(c-.5)/(u*u)-2*correction/(u*u*u);
  p[3][j]=-c/(u*u)-2*(c-.5)/(u*u*u)+6*correction/(u*u*u*u);
 }
 std::cerr<<"centering "<<eb<<" variance "<<var<<" third(Y) "<<m3<<"\n";
 for(int it=0;it<its;it++){
 #pragma omp parallel for num_threads(nth)
  for(int j=1;j<n;j++){
   std::vector<std::array<double,4>>e(nq);double largest=-1e300,s=j*ds;
   for(int k=0;k<nq;k++){auto&z=nodes[(size_t)j*nq+k];auto&a=q[k];
    e[k]={-s*a.b,-a.b,0.,0.};
    for(int i=0;i<3;i++){double d=a.d[i],power=1;
     for(int r=0;r<4;r++){e[k][r]+=power*interp(p[r],z.st[i],z.c[i]);power*=d;}}
    largest=std::max(largest,e[k][0]);}
   double zsum=0,asum=0,vs=0,a2s=0;
   for(int k=0;k<nq;k++){double w=q[k].w*exp(e[k][0]-largest);zsum+=w;
    asum+=w*e[k][1];vs+=w*e[k][2];a2s+=w*e[k][1]*e[k][1];}
   double mean=asum/zsum,third=0;
   for(int k=0;k<nq;k++){double w=q[k].w*exp(e[k][0]-largest),a=e[k][1]-mean;
    third+=w*(e[k][3]+3*a*e[k][2]+a*a*a);}
   out[0][j]=largest+log(zsum);out[1][j]=mean;out[2][j]=(vs+a2s)/zsum-mean*mean;out[3][j]=third/zsum;
  }
  out[0][0]=0;out[1][0]=0;out[2][0]=var;out[3][0]=m3;
  double change=0;for(int j=0;j<n;j++)change=std::max(change,std::abs(out[0][j]-p[0][j]));
  p.swap(out);if(it%5==0||it==its-1)std::cerr<<"iteration "<<it+1<<" change "<<change<<"\n";
 }
 std::ofstream f(argv[5]);f.precision(17);
 for(int j=0;j<n;j++){f<<j*ds;for(int a=0;a<4;a++)f<<" "<<p[a][j];f<<"\n";}
}
