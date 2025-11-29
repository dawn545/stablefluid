#include<GL/glut.h>
#include<stdio.h>
#include<cstdlib>
#include"StableFluid.h"


StableFluid * sim ;
int win_x = 512, win_y = 512;
int win_id;
int dvel = 0;// 初始显示模式：密度场

int mouse_down[3];
int omx, omy, mx, my;

int N;
float dt, diff, visc;
float force, source;   




#define IX(i,j)  ((i) + (sim->size()+2) * (j))

void ClearData()
{
    int size = (sim->size()+2)*(sim->size()+2);
    float* u = sim->velocityU();
    float* v = sim->velocityV();
    float* u_prev = sim->u_prev;
    float* v_prev = sim->v_prev;
    float* dens = sim->density();
    float* dens_prev = sim->dens_prev;

    for(int i=0;i<size;i++)
    {
        u[i]=v[i]=u_prev[i]=v_prev[i]=dens[i]=dens_prev[i]=0.0f;
    }
}


void PreDisplay()
{
    glViewport(0,0,win_x,win_y);
    glMatrixMode(GL_PROJECTION);
    glLoadIdentity();
    gluOrtho2D(0.0,1.0,0.0,1.0);
    glClearColor(0.0f,0.0f,0.0f,1.0f);
    glClear(GL_COLOR_BUFFER_BIT);
}

void PostDisplay()
{
    glutSwapBuffers();
}

void DrawVelocity()
{
    float x,y,h;
    int N =sim->size();
    h= 1.0f/N;
    float* u = sim->velocityU();
    float* v = sim->velocityV();

    glColor3f(1.0f,1.0f,1.0f);
    glLineWidth(1.0f);

    glBegin(GL_LINES);
    
       for(int i=1;i<=N;i++)
       {
        x = (i-0.5f)*h;
           for(int j=1;j<=N;j++)
           {
            y = (j-0.5f)*h;
            glVertex2f(x,y);
            glVertex2f(x+u[IX(i,j)],y+v[IX(i,j)]);
           }
       }
    glEnd();
}

void DrawDensity()
{
    float x,y,h;
    int N =sim->size();
    h = 1.0f/N;
    float* dens = sim->density();

    glBegin(GL_QUADS);
       for(int i =0;i<=N;i++)
       {
        x = (i-0.5f)*h;
        for(int j=0;j<=N;j++)
        {
            y= (j-0.5f)*h;

            int d00 =dens[IX(i,j)];
            int d01 =dens[IX(i,j+1)];
            int d10 =dens[IX(i+1,j)];
            int d11 =dens[IX(i+1,j+1)];

            glColor3f(d00,d00,d00); glVertex2f(x,y);
            glColor3f(d10,d10,d10); glVertex2f(x+h,y);
            glColor3f(d11,d11,d11); glVertex2f(x+h,y+h);
            glColor3f(d01,d01,d01); glVertex2f(x,y+h);
        }
       }
    glEnd();
}

void GetFromUI(float * d,float * u,float * v)
{   
    int N =sim->size();
    int size = (N+2)*(N+2);

    for(int i=0;i<size;i++)
    {
        u[i]=v[i]=d[i]=0.0f;
    }

    if(!mouse_down[0] && !mouse_down[2]) return;

    int i = (int)((mx/(float)win_x)*N+1);
    int j = (int)(((win_y-my)/(float)win_y)*N+1);

    if(i<1 || i>N || j<1 || j>N) return;

    if(mouse_down[0])
    {
        u[IX(i,j)] = force * (mx - omx);
        v[IX(i,j)] = force * (my - omy);
    }

    if(mouse_down[2])
    {
        d[IX(i,j)] = source;
    }

    omx = mx;
    omy = my;

    return;
}

void KeyFunc(unsigned char key,int x,int y)
{
    switch( key )
    {
        case 'c':
        case 'C':
             ClearData();
             break;
        
        case 'q':
        case 'Q':
             delete sim;
             sim = nullptr;
             exit(0);
             break;
        
        case 'v':
        case 'V':
             dvel = !dvel;
             break;   
    }
}

void MouseFunc(int button,int state,int x,int y)
{
    omx = mx = x;//init mouse position
    omy = my = y;

    mouse_down[button] = state == GLUT_DOWN;//mouse state
}

void MotionFunc(int x,int y)
{
    mx = x;
    my = y;
}

void ReshapeFunc(int width,int height)
{
    glutSetWindow(win_id);
    glutReshapeWindow(width,height);

    win_x = width;
    win_y = height;
}

void IdleFunc()
{
    GetFromUI(sim->dens_prev,sim->u_prev,sim->v_prev);
    sim->Step();

    glutSetWindow(win_id);
    glutPostRedisplay();
}

void DisplayFunc()
{
    PreDisplay();

    if(dvel) DrawVelocity();
    else     DrawDensity();

    PostDisplay();
}

void OpenGlutWindow()
{
    glutInitDisplayMode(GLUT_RGBA | GLUT_DOUBLE);

    glutInitWindowPosition(0,0);
    glutInitWindowSize(win_x,win_y);
    win_id = glutCreateWindow("StableFluid");

    glClearColor(0.0f,0.0f,0.0f,1.0f);
    glClear(GL_COLOR_BUFFER_BIT);
    glutSwapBuffers();
    glClear(GL_COLOR_BUFFER_BIT);
    glutSwapBuffers();

    PreDisplay();

    glutKeyboardFunc(KeyFunc);
    glutMouseFunc(MouseFunc);
    glutMotionFunc(MotionFunc);
    glutReshapeFunc(ReshapeFunc);
    glutIdleFunc(IdleFunc);
    glutDisplayFunc(DisplayFunc);
}

int main(int argc,char ** argv)
{
    glutInit(&argc,argv);// 初始化GLUT


    // 检查命令行参数数量
    if ( argc != 1 && argc != 6 ) {
		fprintf ( stderr, "usage : %s N dt diff visc force source\n", argv[0] );
		fprintf ( stderr, "where:\n" );\
		fprintf ( stderr, "\t N      : grid resolution\n" );
		fprintf ( stderr, "\t dt     : time step\n" );
		fprintf ( stderr, "\t diff   : diffusion rate of the density\n" );
		fprintf ( stderr, "\t visc   : viscosity of the fluid\n" );
		fprintf ( stderr, "\t force  : scales the mouse movement that generate a force\n" );
		fprintf ( stderr, "\t source : amount of density that will be deposited\n" );
		exit ( 1 );  // 参数错误退出
	}

    // 设置模拟参数（使用默认值或命令行参数）
	if ( argc == 1 ) {
		N = 64;        // 默认网格分辨率
		dt = 0.1f;     // 默认时间步长
		diff = 0.0f;   // 默认扩散系数
		visc = 0.0f;   // 默认粘性系数
		force = 5.0f;  // 默认力缩放因子
		source = 100.0f; // 默认密度源强度
		fprintf ( stderr, "Using defaults : N=%d dt=%g diff=%g visc=%g force = %g source=%g\n",
			N, dt, diff, visc, force, source );
	} else {
		N = atoi(argv[1]);      // 从命令行读取网格分辨率
		dt = atof(argv[2]);     // 从命令行读取时间步长
		diff = atof(argv[3]);   // 从命令行读取扩散系数
		visc = atof(argv[4]);   // 从命令行读取粘性系数
		force = atof(argv[5]);  // 从命令行读取力缩放因子
		source = atof(argv[6]); // 从命令行读取密度源强度
	}
    
    sim = new StableFluid(N,dt,diff,visc);

	// 打印使用说明
	printf ( "\n\nHow to use this demo:\n\n" );
	printf ( "\t Add densities with the right mouse button\n" );
	printf ( "\t Add velocities with the left mouse button and dragging the mouse\n" );
	printf ( "\t Toggle density/velocity display with the 'v' key\n" );
	printf ( "\t Clear the simulation by pressing the 'c' key\n" );
	printf ( "\t Quit by pressing the 'q' key\n" );
    
    
    
    ClearData();
    OpenGlutWindow();

    glutMainLoop();

    exit(0);
}