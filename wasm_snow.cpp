// ============================================================================
//  雪結晶シミュレーション : 小林モデル (Kobayashi 1993) フェーズフィールド法
//  --- WebAssembly 版 (計算コアは全部 C++。JS は UI と canvas 転送のみ) ---
//
//  R. Kobayashi, "Modeling and numerical simulations of dendritic crystal
//  growth", Physica D 63 (1993) 410-423.
//
//  位相場 phi (0=液相/水蒸気, 1=固相/氷) と 無次元温度 T を連立で解く:
//      tau * dphi/dt = eps^2 * lap(phi)
//                      + d/dy( eps*eps' * dphi/dx ) - d/dx( eps*eps' * dphi/dy )
//                      + phi(1-phi)(phi - 1/2 + m)
//      dT/dt = lap(T) + K * dphi/dt                 (潜熱の放出)
//      m(T)  = (alpha/pi) * arctan( gamma * (T_eq - T) )
//  異方性 (J回対称):
//      eps(theta)  = ebar * (1 + delta * cos(J*(theta - theta0)))
//      eps'(theta) = -ebar * J * delta * sin(J*(theta - theta0))
//  境界条件は周期境界・単純中心差分・5点ラプラシアン。phi はクリップしない。
//  結果は phi を matplotlib "bone" カラーマップで RGBA バッファに描く。
// ============================================================================
#include <emscripten.h>
#include <vector>
#include <cstdint>
#include <cmath>
#include <algorithm>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

// ---- grid + fields ----
static int N = 0;
static std::vector<double> phi, T, phiN, TN, a, ax, ay;
static std::vector<uint8_t> RGBA;
static int g_steps = 0;

// ---- parameters (defaults match the reference JS N=300 preset) ----
static double g_dx=0.03, g_dt=1.0e-4, g_tau=3.0e-4;
static double g_ebar=0.010, g_delta=0.04, g_theta0=0.20;
static int    g_J=6;
static double g_alpha=0.90, g_gamma=10.0, g_Teq=1.0, g_K=1.80;
static double g_Tinit=0.0, g_seed_r=5.0;

static inline int wrap(int k,int n){ return k<0 ? k+n : (k>=n ? k-n : k); }

// matplotlib "bone" colormap (exact piecewise-linear control points)
static void bone(double x, uint8_t& R, uint8_t& G, uint8_t& B){
    if(x<0.0) x=0.0; if(x>1.0) x=1.0;
    double r,g,b;
    if(x<=0.746032) r=0.652778/0.746032*x;
    else            r=0.652778+(1.0-0.652778)/(1.0-0.746032)*(x-0.746032);
    if(x<=0.365079)      g=0.319444/0.365079*x;
    else if(x<=0.746032) g=0.319444+(0.777778-0.319444)/(0.746032-0.365079)*(x-0.365079);
    else                 g=0.777778+(1.0-0.777778)/(1.0-0.746032)*(x-0.746032);
    if(x<=0.365079) b=0.444444/0.365079*x;
    else            b=0.444444+(1.0-0.444444)/(1.0-0.365079)*(x-0.365079);
    auto to8=[](double v)->uint8_t{ v=std::clamp(v,0.0,1.0); return (uint8_t)std::lround(v*255.0); };
    R=to8(r); G=to8(g); B=to8(b);
}

extern "C" {

EMSCRIPTEN_KEEPALIVE int  snow_n(){ return N; }
EMSCRIPTEN_KEEPALIVE int  snow_steps(){ return g_steps; }
// live-adjustable parameters (read fresh every step -> no reset needed)
EMSCRIPTEN_KEEPALIVE void snow_set_J(int v){ g_J=v; }
EMSCRIPTEN_KEEPALIVE void snow_set_alpha(double v){ g_alpha=v; }
EMSCRIPTEN_KEEPALIVE void snow_set_delta(double v){ g_delta=v; }
EMSCRIPTEN_KEEPALIVE void snow_set_K(double v){ g_K=v; }
EMSCRIPTEN_KEEPALIVE void snow_set_ebar(double v){ g_ebar=v; }
EMSCRIPTEN_KEEPALIVE void snow_set_theta0(double v){ g_theta0=v; }

// (re)allocate for an N x N grid and drop a small circular ice seed in the centre
EMSCRIPTEN_KEEPALIVE
int snow_init(int n){
    N=n; size_t n2=(size_t)N*N;
    phi.assign(n2,0.0);  T.assign(n2,g_Tinit);
    phiN.assign(n2,0.0); TN.assign(n2,0.0);
    a.assign(n2,0.0); ax.assign(n2,0.0); ay.assign(n2,0.0);
    RGBA.assign(n2*4,0);
    g_steps=0;
    int c=N/2;
    for(int i=0;i<N;++i) for(int j=0;j<N;++j){
        double r=std::sqrt((double)(j-c)*(j-c)+(double)(i-c)*(i-c));
        if(r<g_seed_r) phi[(size_t)i*N+j]=1.0;
    }
    return N;
}

// advance the simulation by `nsteps` (Kobayashi/Biner two-pass central-difference)
EMSCRIPTEN_KEEPALIVE
void snow_step(int nsteps){
    if(N<=0) return;
    const double dx=g_dx, dt=g_dt, tau=g_tau, ebar=g_ebar, delta=g_delta, theta0=g_theta0;
    const int J=g_J;
    const double alpha=g_alpha, gamma=g_gamma, Teq=g_Teq, K=g_K;
    const double inv2dx=1.0/(2.0*dx), invdx2=1.0/(dx*dx);

    for(int s=0;s<nsteps;++s){
        // pass 1: gradients + anisotropy  a = eps*eps',  a*phi_x,  a*phi_y
        for(int i=0;i<N;++i){ int im=wrap(i-1,N)*N, ip=wrap(i+1,N)*N, i0=i*N;
            for(int j=0;j<N;++j){ int jm=wrap(j-1,N), jp=wrap(j+1,N);
                double phix=(phi[i0+jp]-phi[i0+jm])*inv2dx;
                double phiy=(phi[ip+j] -phi[im+j] )*inv2dx;
                double th=std::atan2(phiy,phix);
                double ang=J*(th-theta0);
                double eps =ebar*(1.0+delta*std::cos(ang));
                double epsd=-ebar*J*delta*std::sin(ang);
                double av=eps*epsd; int idx=i0+j;
                a[idx]=av; ax[idx]=av*phix; ay[idx]=av*phiy;
            }
        }
        // pass 2: cross term + eps^2*lap(phi) + reaction, and temperature update
        for(int i=0;i<N;++i){ int im=wrap(i-1,N)*N, ip=wrap(i+1,N)*N, i0=i*N;
            for(int j=0;j<N;++j){ int jm=wrap(j-1,N), jp=wrap(j+1,N); int idx=i0+j;
                double cross=(ax[ip+j]-ax[im+j])*inv2dx - (ay[i0+jp]-ay[i0+jm])*inv2dx;
                double phix=(phi[i0+jp]-phi[i0+jm])*inv2dx;
                double phiy=(phi[ip+j] -phi[im+j] )*inv2dx;
                double th=std::atan2(phiy,phix);
                double eps=ebar*(1.0+delta*std::cos(J*(th-theta0)));
                double pij=phi[idx];
                double lapphi=(phi[ip+j]+phi[im+j]+phi[i0+jp]+phi[i0+jm]-4.0*pij)*invdx2;
                double Tij=T[idx];
                double m=(alpha/M_PI)*std::atan(gamma*(Teq-Tij));
                double react=pij*(1.0-pij)*(pij-0.5+m);
                double dphi=(cross+eps*eps*lapphi+react)/tau;
                double lapT=(T[ip+j]+T[im+j]+T[i0+jp]+T[i0+jm]-4.0*Tij)*invdx2;
                phiN[idx]=pij+dt*dphi;                    // no clipping (keeps branching)
                TN[idx] =Tij+dt*(lapT+K*dphi);
            }
        }
        std::swap(phi,phiN); std::swap(T,TN);
        ++g_steps;
    }
}

// bone-colormap the phase field into the RGBA framebuffer; returns its pointer
EMSCRIPTEN_KEEPALIVE
uint8_t* snow_render(){
    size_t n2=(size_t)N*N;
    for(size_t k=0;k<n2;++k){ double v=phi[k]; if(v<0)v=0; else if(v>1)v=1;
        uint8_t R,G,B; bone(v,R,G,B);
        RGBA[k*4]=R; RGBA[k*4+1]=G; RGBA[k*4+2]=B; RGBA[k*4+3]=255; }
    return RGBA.data();
}

// fraction of cells that are solid (phi > 0.5)
EMSCRIPTEN_KEEPALIVE
double snow_solid(){
    size_t n2=(size_t)N*N, s=0;
    for(size_t k=0;k<n2;++k) if(phi[k]>0.5) ++s;
    return n2? (double)s/n2 : 0.0;
}

}  // extern "C"
