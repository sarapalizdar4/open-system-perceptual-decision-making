"""Generate the double-pulse version from the archived one-pulse integrator.
Only add state input and output to run(), leaving its generator and evolution unchanged."""
from pathlib import Path
import subprocess
s=Path('single.cpp').read_text().split('extern "C"')[0]
s=s.replace('// One fixed-length pulse.', '// Two consecutive fixed-length pulses.')
s=s.replace('double H, double tol) {','double H, double tol, const State *in, State *out) {')
s=s.replace('    for(int step=0;', '    if(in) s=*in; // carry all entries, including complex off-diagonal elements\n    for(int step=0;')
s=s.replace('    double total=', '    if(out) *out=s; // complete and unprojected, before the diagnostic readout\n    double total=')
assert s.count('if(in)')==1 and s.count('if(out)')==1
s+="""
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
"""
Path('sequence.cpp').write_text(s)
subprocess.run(['sh','-c',Path('build.sh').read_text().replace('single.cpp','sequence.cpp').replace('propagator.so','sequence.so')],check=True)
