/* Continuous native L-BFGS-B gateway with an accepted-point transform.
 * Uses the independently installed BSD L-BFGS-B-C kernel.  The generated
 * kernel patch handles changed NEW_X points; it does not restart setulb.
 * [x,F,g,stats] = r4a_lbfgsb_mex(x0,m,maxIter,maxCalls,objective,accept)
 * objective: [F,g]=objective(x)
 * accept: [xnew,Fnew,gnew,stop]=accept(xbase,Fbase,gbase,iteration)
 * Bounds are x>=0. Native factr=pgtol=0; common stopping is in accept.
 */
#include "lbfgsb.h"
#include <limits.h>
#include <string.h>

#define R4A_CHANGED_X 5

static void require_vector(const mxArray *a, mwSize n, const char *name)
{
    mwSize j;
    const double *v;
    if (!mxIsDouble(a) || mxIsComplex(a) || mxIsSparse(a) ||
        mxGetM(a) != n || mxGetN(a) != 1)
        mexErrMsgIdAndTxt("R4A:LBFGSBShape", "%s must be a full real double column vector.", name);
    v = mxGetPr(a);
    for (j=0; j<n; ++j)
        if (!mxIsFinite(v[j]))
            mexErrMsgIdAndTxt("R4A:LBFGSBFinite", "%s must be finite.", name);
}

static double require_scalar(const mxArray *a, const char *name)
{
    double v;
    if (!mxIsDouble(a) || mxIsComplex(a) || mxIsSparse(a) ||
        mxGetNumberOfElements(a) != 1)
        mexErrMsgIdAndTxt("R4A:LBFGSBScalar", "%s must be a real double scalar.", name);
    v = mxGetScalar(a);
    if (!mxIsFinite(v))
        mexErrMsgIdAndTxt("R4A:LBFGSBFinite", "%s must be finite.", name);
    return v;
}

static integer require_positive_integer(const mxArray *a, const char *name)
{
    double v = require_scalar(a,name);
    if (v<1 || v!=floor(v) || v>2147483647.0)
        mexErrMsgIdAndTxt("R4A:LBFGSBBudget", "%s must be a positive int32-range integer.", name);
    return (integer)v;
}

static mxArray *copy_vector(const double *v, mwSize n)
{
    mxArray *a=mxCreateDoubleMatrix(n,1,mxREAL);
    memcpy(mxGetPr(a),v,n*sizeof(double));
    return a;
}

static void put_number(mxArray *s, const char *name, double value)
{
    mxSetField(s,0,name,mxCreateDoubleScalar(value));
}

static void invoke_callback(int nlhs, mxArray *lhs[], int nrhs, mxArray *rhs[])
{
    mxArray *exception=mexCallMATLABWithTrap(nlhs,lhs,nrhs,rhs,"feval");
    if(exception!=NULL){
        const mxArray *id=mxGetProperty(exception,0,"identifier");
        const mxArray *message=mxGetProperty(exception,0,"message");
        char *id_text=id?mxArrayToString(id):NULL;
        char *message_text=message?mxArrayToString(message):NULL;
        /* Keep the callback's identifier so the MATLAB adapter catches
         * only explicit budget/numerical events, not unrelated errors. */
        mexErrMsgIdAndTxt(id_text && id_text[0]?id_text:"R4A:LBFGSBCallback", "%s",
            message_text?message_text:"MATLAB callback failed.");
    }
}

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
    integer n,m,max_iter,max_calls,task=START,csave=START,iprint=-1;
    integer iterations=0,calls=0,changed_steps=0;
    integer *nbd,*iwa;
    integer isave[44]={0};
    logical lsave[4]={0};
    double dsave[29]={0};
    double *x,*g,*l,*u,*wa,F=0,factr=0,pgtol=0;
    double final_f=0,*final_x,*final_g;
    mwSize j,nw,wn;
    int stop=0,have_accepted=0;
    mxArray *lhs[4],*rhs[5];
    const char *fields[]={"task","iterations","internal_calls","changed_steps",
        "skipped_updates","memory_pairs","native_updates","stopped_by_hook"};

    if(nrhs!=6 || nlhs!=4)
        mexErrMsgIdAndTxt("R4A:LBFGSBArity","Supply six inputs and request four outputs.");
    nw=mxGetM(prhs[0]);
    if(nw<1 || nw>(mwSize)LONG_MAX)
        mexErrMsgIdAndTxt("R4A:LBFGSBDimension","Invalid variable count.");
    require_vector(prhs[0],nw,"x0");
    n=(integer)nw;
    m=require_positive_integer(prhs[1],"memory");
    max_iter=require_positive_integer(prhs[2],"max_iters");
    max_calls=require_positive_integer(prhs[3],"max_total_iters");
    if(!mxIsClass(prhs[4],"function_handle") || !mxIsClass(prhs[5],"function_handle"))
        mexErrMsgIdAndTxt("R4A:LBFGSBCallback","objective and accept must be function handles.");
    /* Kernel uses signed integer products for workspace offsets. */
    if((2.0*(double)m+5.0)*(double)n+11.0*(double)m*m+8.0*m > (double)LONG_MAX)
        mexErrMsgIdAndTxt("R4A:LBFGSBWorkspace","Workspace exceeds the native integer range.");
    wn=(mwSize)(2*m+5)*nw+11*(mwSize)m*m+8*(mwSize)m;
    x=(double*)mxCalloc(nw,sizeof(double));
    g=(double*)mxCalloc(nw,sizeof(double));
    l=(double*)mxCalloc(nw,sizeof(double));
    u=(double*)mxCalloc(nw,sizeof(double));
    wa=(double*)mxCalloc(wn,sizeof(double));
    nbd=(integer*)mxCalloc(nw,sizeof(integer));
    iwa=(integer*)mxCalloc(3*nw,sizeof(integer));
    final_x=(double*)mxCalloc(nw,sizeof(double));
    final_g=(double*)mxCalloc(nw,sizeof(double));
    memcpy(x,mxGetPr(prhs[0]),nw*sizeof(double));
    for(j=0;j<nw;++j){
        if(x[j]<0) mexErrMsgIdAndTxt("R4A:LBFGSBFeasibility","x0 must be nonnegative.");
        nbd[j]=1;
    }

    while(iterations<max_iter && calls<max_calls){
        ++calls;
        setulb(&n,&m,x,l,u,nbd,&F,g,&factr,&pgtol,wa,iwa,&task,&iprint,
            &csave,lsave,isave,dsave);
        if(IS_FG(task)){
            rhs[0]=(mxArray*)prhs[4];
            rhs[1]=copy_vector(x,nw);
            invoke_callback(2,lhs,2,rhs);
            F=require_scalar(lhs[0],"objective value");
            require_vector(lhs[1],nw,"objective gradient");
            memcpy(g,mxGetPr(lhs[1]),nw*sizeof(double));
            mxDestroyArray(rhs[1]);
            mxDestroyArray(lhs[0]);mxDestroyArray(lhs[1]);
            if(task==FG_START){
                memcpy(final_x,x,nw*sizeof(double));
                memcpy(final_g,g,nw*sizeof(double));final_f=F;have_accepted=1;
            }
            continue;
        }
        if(task==NEW_X){
            int changed=0;
            double requested_stop;
            ++iterations;
            rhs[0]=(mxArray*)prhs[5];
            rhs[1]=copy_vector(x,nw);
            rhs[2]=mxCreateDoubleScalar(F);
            rhs[3]=copy_vector(g,nw);
            rhs[4]=mxCreateDoubleScalar((double)iterations);
            invoke_callback(4,lhs,5,rhs);
            require_vector(lhs[0],nw,"accepted x");
            F=require_scalar(lhs[1],"accepted objective value");
            require_vector(lhs[2],nw,"accepted gradient");
            if(mxIsLogicalScalar(lhs[3])) requested_stop=(double)mxIsLogicalScalarTrue(lhs[3]);
            else requested_stop=require_scalar(lhs[3],"stop flag");
            if(requested_stop!=0 && requested_stop!=1)
                mexErrMsgIdAndTxt("R4A:LBFGSBStop","stop must be scalar true or false.");
            for(j=0;j<nw;++j){
                double value=mxGetPr(lhs[0])[j];
                if(value<0) mexErrMsgIdAndTxt("R4A:LBFGSBFeasibility","Accepted point must be nonnegative.");
                if(value!=x[j]) changed=1;
                x[j]=value;
            }
            memcpy(g,mxGetPr(lhs[2]),nw*sizeof(double));
            memcpy(final_x,x,nw*sizeof(double));
            memcpy(final_g,g,nw*sizeof(double));final_f=F;have_accepted=1;
            for(j=1;j<5;++j) mxDestroyArray(rhs[j]);
            for(j=0;j<4;++j) mxDestroyArray(lhs[j]);
            if(changed){task=R4A_CHANGED_X;++changed_steps;}
            stop=(requested_stop!=0);
            if(stop) break;
            continue;
        }
        break;
    }
    if(!have_accepted)
        mexErrMsgIdAndTxt("R4A:LBFGSBInitial","Initial objective was not evaluated.");
    /* Never expose an unfinished line-search trial after an internal cap. */
    plhs[0]=copy_vector(final_x,nw);
    plhs[1]=mxCreateDoubleScalar(final_f);
    plhs[2]=copy_vector(final_g,nw);
    plhs[3]=mxCreateStructMatrix(1,1,8,fields);
    put_number(plhs[3],"task",(double)task);
    put_number(plhs[3],"iterations",(double)iterations);
    put_number(plhs[3],"internal_calls",(double)calls);
    put_number(plhs[3],"changed_steps",(double)changed_steps);
    put_number(plhs[3],"skipped_updates",(double)isave[25]);
    put_number(plhs[3],"memory_pairs",(double)isave[27]);
    put_number(plhs[3],"native_updates",(double)isave[30]);
    put_number(plhs[3],"stopped_by_hook",(double)stop);
    mxFree(x);mxFree(g);mxFree(l);mxFree(u);mxFree(wa);mxFree(nbd);mxFree(iwa);
    mxFree(final_x);mxFree(final_g);
}
