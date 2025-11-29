#include"StableFluid.h"
#include<cstring>
#include<cmath>
#include<cstdlib>
#include<algorithm>
#define Swap(x0,x){float * tmp=x0;x0=x;x=tmp;}

StableFluid::StableFluid(int N_,float dt_,float diff_,float visc_):N(N_),dt(dt_),diff(diff_),visc(visc_)
{
    int size = (N+2)*(N+2);
    u = new float[size]();
    v = new float[size]();
    dens = new float[size]();

    u_prev = new float[size]();
    v_prev = new float[size]();
    dens_prev = new float[size]();

}

StableFluid::~StableFluid()
{
    delete[] u;
    delete[] v;
    delete[] dens;
    delete[] u_prev;
    delete[] v_prev;
    delete[] dens_prev;
}

void StableFluid::AddSource(float * x,float *s)
{
    int size =(N+2)*(N+2);
    for(int i=0;i<size;i++)
    {
        x[i]+=s[i]*dt;
    }
}

void StableFluid::SetBnd(int b,float * x)//have problems
{
    for(int i=1;i<=N ;i++){
        x[IX(0,i)]= b==1 ? -x[IX(1,i)]:x[IX(1,i)];
        x[IX(N+1,i)]= b==1 ? -x[IX(N,i)]:x[IX(N,i)];
        x[IX(i,0)]= b==2 ? -x[IX(i,1)]:x[IX(i,1)];
        x[IX(i,N+1)]= b==2 ? -x[IX(i,N)]:x[IX(i,N)];
    }

    x[IX(0,0)]=0.5f*(x[IX(1,0)]+x[IX(0,1)]);
    x[IX(0,N+1)]=0.5f*(x[IX(1,N+1)]+x[IX(0,N)]);
    x[IX(N+1,0)]=0.5f*(x[IX(N,0)]+x[IX(N+1,1)]);
    x[IX(N+1,N+1)]=0.5f*(x[IX(N,N+1)]+x[IX(N+1,N)]);
}

void StableFluid::LinSolve(int b,float * x,float * x0,float a,float c)
{
    for(int k=0;k<20;k++)
    {
        for(int i=1;i<=N;i++)
        {
            for(int j=1;j<=N;j++)
            {
                x[IX(i,j)]=(x0[IX(i,j)]+a*(x[IX(i-1,j)]+x[IX(i+1,j)]+x[IX(i,j-1)]+x[IX(i,j+1)])) / c;
            }
        }
        SetBnd(b,x);
    }
}

void StableFluid::Diffuse(int b,float * x,float * x0,float diff)
{
    float a= dt * diff * N * N;

    LinSolve(b,x,x0,a,1+4*a);
}

void StableFluid::Advect(int b,float * d,float * d0,float * u,float * v)
{
    float x,y,dt0;
    dt0 = dt*N;

    for(int i=1;i<=N;i++)
    {
        for(int j=1;j<=N;j++)
        {
            x = i-dt0*u[IX(i,j)];
            y = j-dt0*v[IX(i,j)];
            if(x<0.5f) x=0.5f;
            if(x>N+0.5f) x=N+0.5f;
            if(y<0.5f) y=0.5f;
            if(y>N+0.5f) y=N+0.5f;
            int i0 = (int) x;
            int i1 = i0+1;
            int j0 = (int) y;
            int j1 = j0+1;
            float s1 = x - i0;
            float s0 = 1 - s1;
            float t1 = y - j0;
            float t0 = 1 - t1;

            d[IX(i,j)] = s0*(t0*d0[IX(i0,j0)]+t1*d0[IX(i0,j1)])+
                         s1*(t0*d0[IX(i1,j0)]+t1*d0[IX(i1,j1)]);
        }
    }
    SetBnd(b,d);
}

void StableFluid::Project(float * u,float * v,float * p,float * div)
{
    for(int i=1;i<=N;i++)
    {
        for(int j=1;j<=N;j++)
        {
            div[IX(i,j)]= -0.5f*(u[IX(i+1,j)]-u[IX(i-1,j)]+v[IX(i,j+1)]-v[IX(i,j-1)])/N;
            p[IX(i,j)]=0;
        }
    }
    SetBnd(0,div);
    SetBnd(0,p);

    LinSolve(0,p,div,1,4);

    for(int i=1;i<=N;i++)
    {
        for(int j=1;j<=N;j++)
        {
            u[IX(i,j)] -= 0.5f*N*(p[IX(i+1,j)]-p[IX(i-1,j)]);
            v[IX(i,j)] -= 0.5f*N*(p[IX(i,j+1)]-p[IX(i,j-1)]);
        }
    }
    SetBnd(1,u);
    SetBnd(2,v);
}

void StableFluid::DensStep()
{
    AddSource(dens,dens_prev);
    Swap(dens_prev,dens);
    Diffuse(0,dens,dens_prev,diff);
    Swap(dens_prev,dens);
    Advect(0,dens,dens_prev,u,v);
}

void StableFluid::VelStep()
{
    AddSource(u,u_prev);
    AddSource(v,v_prev);
    Swap(u_prev,u);
    Diffuse(1,u,u_prev,visc);
    Swap(v_prev,v);
    Diffuse(2,v,v_prev,visc);
    Project(u,v,u_prev,v_prev);
    Swap(u_prev,u);
    Swap(v_prev,v);
    Advect(1,u,u_prev,u_prev,v_prev);
    Advect(2,v,v_prev,u_prev,v_prev);
    Project(u,v,u_prev,v_prev);
}

void StableFluid::Step()
{
    VelStep();
    DensStep();
}