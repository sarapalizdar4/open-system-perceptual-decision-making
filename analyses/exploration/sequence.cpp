// Two consecutive fixed-length pulses. Taylor action on a 41x41 Hermitian matrix.
// Matrix coordinates are [row][column]. Only the upper triangle is stored.
#include <cmath>
#include <algorithm>
#include <cstdio>
constexpr int N=41, L=48;
struct alignas(64) State { double x[N+2][L],y[N+2][L]; };
static inline double run(double U,double V,double B,double H, double tol, const State *in, State *out) {
    // Generator is shifted by +2U I on the vectorized state during each step.
    const double ip=U+V, im=U-V, sh=2*U;
    const double rad=sh+4*std::abs(H)+std::abs(B)*40;
    int nstep=std::max(1,(int)std::ceil(rad/6.0));
    double dt=1./nstep, scale=std::exp(-sh*dt);
    State a={},b={},s={}; double amp[N+2]={},z=0;
    // Sample the truncated N(0,1) probabilities on [-1,1], then take square roots.
    for(int i=1;i<=N;i++){
        const double x=(i-21)/20.0;
        amp[i]=std::exp(-0.25*x*x);
        z+=amp[i]*amp[i];
    }
    for(int i=1;i<=N;i++)for(int j=i;j<=N;j++) s.x[i][j]=amp[i]*amp[j]/z;
    if(in) s=*in; // carry all entries, including complex off-diagonal elements
    for(int step=0;step<nstep;step++){
        State *p=&a,*q=&b;
        for(int i=1;i<=N;i++) for(int j=i;j<=N;j++){ p->x[i][j]=s.x[i][j];p->y[i][j]=s.y[i][j]; }
        for(int k=1;k<=95;k++){
            double f=dt/k,h=H*f,g=B*f,maximum=0;
            double fp=ip*f, fm=im*f;
            for(int i=1;i<=N;i++){
                double diag=(2*h)*(p->y[i-1][i]-p->y[i][i+1])+fp*p->x[i-1][i-1]+fm*p->x[i+1][i+1]+(i==1?fm:i==N?fp:0)*p->x[i][i];
                q->x[i][i]=diag;s.x[i][i]+=diag;
                maximum=std::max(maximum,std::abs(diag));
                double end=(i==1?fm*.5:0.0);
                #pragma omp simd reduction(max:maximum)
                for(int j=i+1;j<=N;j++){
                    const double w=(i-j)*g;
                    const double corr=end+(j==N?fp*.5:0.0);
                    double x=corr*p->x[i][j]+w*p->y[i][j]+h*(p->y[i-1][j]+p->y[i+1][j]-p->y[i][j-1]-p->y[i][j+1]);
                    double y=corr*p->y[i][j]-w*p->x[i][j]-h*(p->x[i-1][j]+p->x[i+1][j]-p->x[i][j-1]-p->x[i][j+1]);
                    q->x[i][j]=x;q->y[i][j]=y;s.x[i][j]+=x;s.y[i][j]+=y;
                    maximum=std::max(maximum,std::max(std::abs(x),std::abs(y)));
                }
            }
            if(maximum<tol && k>rad*dt+1) break;
            std::swap(p,q);
        }
        for(int i=1;i<=N;i++)for(int j=i;j<=N;j++){s.x[i][j]*=scale;s.y[i][j]*=scale;}
    }
    if(out) *out=s; // complete and unprojected, before the diagnostic readout
    double total=0,right=0.5*s.x[21][21];
    for(int j=1;j<=N;j++){total+=s.x[j][j]; if(j>21)right+=s.x[j][j];}
    if(std::abs(total-1)>1e-7) return -1;
    return right/total;
}

extern "C" void sequence(double muQ,double DQ,double muM,double DM,double alpha,double* out) {
    constexpr double T=.120, cs[3]={3.2,6.4,12.8};
    double U[3],V[3],B[3],H=T*(1-alpha)*DQ;
    State first[3];
    for(int i=0;i<3;i++){
        double c=cs[i];
        U[i]=T*alpha*c*DM/2.0; V[i]=T*alpha*c*muM/2.0;
        B[i]=T*(1-alpha)*muQ*c/N;
        out[i]=run(U[i],V[i],B[i],H,2e-16,nullptr,&first[i]);
    }
    const int source[6]={0,1,0,2,1,2}, dest[6]={1,0,2,0,2,1};
    for(int k=0;k<6;k++){
        int j=dest[k];
        out[3+k]=run(U[j],V[j],B[j],H,2e-16,&first[source[k]],nullptr);
    }
}
