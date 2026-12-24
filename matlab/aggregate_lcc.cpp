// Batch evaluation for the same ranked prefixes as simuDisintegration_given_P.
// The only output is the aggregate LCC drop for each budget and strategy.
#include "mex.h"
#include <algorithm>
#include <vector>
#include <numeric>
using namespace std;
static int root(vector<int>& p, int i){
    while (p[i]>=0) {int next=p[i]; if (p[next]>=0) p[i]=p[next]; i=next;}
    return i;
}
void mexFunction(int nlhs,mxArray **out,int nrhs,const mxArray **in){
    if (nrhs!=9 || nlhs!=1) mexErrMsgTxt("Expected nine arrays");
    for (int i=0;i<9;++i) if (!mxIsDouble(in[i])||mxIsSparse(in[i])||mxIsComplex(in[i])) mexErrMsgTxt("Expected full doubles");
    auto ptr=[&](int i){return mxGetPr(in[i]);};
    int n=mxGetNumberOfElements(in[0]),nv=mxGetNumberOfElements(in[1]),m=mxGetM(in[2]),
        k=mxGetN(in[2]),a=mxGetNumberOfElements(in[3]),e=mxGetM(in[4]);
    if (mxGetN(in[4])!=2 || mxGetNumberOfElements(in[5])!=nv || mxGetNumberOfElements(in[6])!=m+1 ||
        mxGetNumberOfElements(in[7])!=int(ptr(6)[m])) mexErrMsgTxt("Invalid dimensions");
    auto indices=[&](int i,int upper){
        vector<int> v;
        for (size_t j=0;j<mxGetNumberOfElements(in[i]);++j){
            double x=ptr(i)[j]; if (!(x>=1 && x<=upper && int(x)==x)) mexErrMsgTxt("Bad index");
            v.push_back(int(x)-1);
        }
        return v;
    };
    auto ends=indices(4,n),edge=indices(5,e),ids=indices(7,n+nv);
    int total=mxGetNumberOfElements(in[7]);
    for(int j=0;j<m;++j) if(!(ptr(6)[j]>=0 && ptr(6)[j]<=ptr(6)[j+1] && ptr(6)[j+1]<=total)) mexErrMsgTxt("Offsets");
    if(mxGetNumberOfElements(in[8])!=1 || ptr(8)[0]!=n) mexErrMsgTxt("Connected graph required");
    vector<int> p(n),cut(e),seen(n+nv);
    out[0]=mxCreateDoubleMatrix(a,k,mxREAL);
    for(int t=0;t<k;t++){
        fill(seen.begin(),seen.end(),0);fill(cut.begin(),cut.end(),0);
        int next=0;double spent=0;
        for(int b=0;b<a;b++){
            while(next<m){
                int c=int(ptr(2)[next+m*t])-1;
                if(c<0 || c>=m) mexErrMsgTxt("Invalid order");
                int first=ptr(6)[c],last=ptr(6)[c+1];
                double cn=0,cv=0;
                for(int j=first;j<last;j++){
                    int z=ids[j]; if(!seen[z]){if(z<n)cn+=ptr(0)[z];else cv+=ptr(1)[z-n];}
                }
                if(spent+(cn+cv)>ptr(3)[b])break;
                spent+=cn+cv;
                for(int j=first;j<last;j++){
                    int z=ids[j];seen[z]=1;if(z>=n)cut[edge[z-n]]=1;
                }
                next++;
            }
            fill(p.begin(),p.end(),-1);int best=0;
            for(int j=0;j<e;j++){
                int u=ends[j],v=ends[j+e];if(cut[j]||seen[u]||seen[v])continue;
                int i=root(p,u),l=root(p,v);if(i==l)continue;
                if(p[i]>p[l])swap(i,l);
                p[i]+=p[l];p[l]=i;best=max(best,-p[i]);
            }
            mxGetPr(out[0])[b+t*a]=n-best;
        }
    }
}
