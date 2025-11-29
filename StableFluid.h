#pragma once

class StableFluid{
public:
    StableFluid(int N,float dt,float diff,float visc);
    ~StableFluid();

    void Step();
    void DensStep();
    void VelStep();

    int size(){return N;}
    float* density(){return dens;}
    float* velocityU(){return u;}
    float* velocityV(){return v;}
    float getDt() const{return dt;}
    float getDiff() const {return diff;}
    float getVisc() const {return visc;}
    float *dens_prev;
    float *u_prev;
    float *v_prev;

private:

    int N;
    float dt;
    float diff;
    float visc;

    float *dens;
    float *u;
    float *v;
    
    void AddSource(float * x,float * s);
    void SetBnd(int b,float * x);
    void LinSolve(int b,float * x,float * x0,float a,float c);
    void Diffuse(int b,float * x,float * x0,float diff);
    void Advect(int b,float * d,float * d0,float * u,float * v);
    void Project(float * u,float * v,float * p,float * div);
    inline int IX(int i,int j) const { return i + (N+2) * j; }
};