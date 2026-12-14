#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <cfenv>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <cstdint>
#include <omp.h>
#include <xmmintrin.h>
using namespace std;

inline double add(double first,double second){
    asm("addsd %1,%0":"+x"(first):"x"(second)); return first;
}
inline double mul(double first,double second){
    asm("mulsd %1,%0":"+x"(first):"x"(second)); return first;
}
inline double divide(double first,double second){
    asm("divsd %1,%0":"+x"(first):"x"(second)); return first;
}
inline double root(double value){
    double result; asm("sqrtsd %1,%0":"=x"(result):"x"(value)); return result;
}
void rounding(){
    if(fesetround(FE_UPWARD) || (_mm_getcsr()&0xe040)!=0x4000) abort();
}
struct I {
    double lo,hi;
    I()=default;
    I(double value):lo(value),hi(value){}
    I(double low,double high):lo(low),hi(high){}
    double mag()const{return max(-lo,hi);}
    double mid()const{return (lo+hi)*.5;}
    double rad(double center)const{return max(add(center,-lo),add(hi,-center));}
};
inline I operator-(I val){return {-val.hi,-val.lo};}
inline I operator+(I left,I right){return {-add(-left.lo,-right.lo),add(left.hi,right.hi)};}
inline I operator-(I left,I right){return left+(-right);}
inline I operator*(I val,double scale){
    if(scale<0) return {-mul(-val.hi,scale),mul(val.lo,scale)};
    return {-mul(-val.lo,scale),mul(val.hi,scale)};
}
inline I operator*(I left,I right){
    if(right.lo>=0) return {-mul(-left.lo,left.lo<0?right.hi:right.lo),mul(left.hi,left.hi<0?right.lo:right.hi)};
    if(right.hi<=0) return (-left)*(-right);
    return {-max(mul(-left.lo,right.hi),mul(-left.hi,right.lo)),max(mul(left.hi,right.hi),mul(left.lo,right.lo))};
}
inline I inv(I val){assert(val.lo>0);return {-divide(-1,val.hi),divide(1,val.lo)};}
inline I sq(I val){double small=max({0.,val.lo,-val.hi});return {-mul(-small,small),mul(val.mag(),val.mag())};}
inline I length(I val){
    assert(val.lo>0);
    double lower=root(val.lo); uint64_t bits; memcpy(&bits,&lower,8); --bits; memcpy(&lower,&bits,8);
    return {lower,root(val.hi)};
}
inline I sym(double radius){return {-radius,radius};}
struct Phase {I sn,cs;};
inline Phase operator*(Phase left,Phase right){
    return {left.sn*right.cs+left.cs*right.sn,left.cs*right.cs-left.sn*right.sn};
}
struct Term {double left,right; I poly[4];};
struct Chart {double key,eta,center[6],jac[6][6];};
using Box=array<I,6>;
struct Region {char name[16]; Box box;};
struct Data {
    I pi7,cosine,ax,ay,scale;
    double target;
    Phase circle[64]; I factorial[9]; Term terms[10];
    double rb[30],cb[21],nodes[30][21],contacts[5][4];
    Chart charts[1530]; Region regions[99];
} input;
inline Phase trig(I angle){
    int index=int(round(angle.mid()*10.185916357881302));
    I reduced=angle-input.pi7*(index*7./32);
    double center=reduced.mid(),error=add(reduced.rad(center),1e-21);
    assert(abs(center)<.051);
    I square=sq(I(center)),sn=input.factorial[7],cs=input.factorial[8];
    for(int pos=6;pos>=0;pos-=2){
        cs=input.factorial[pos]+square*cs;
        if(pos) sn=input.factorial[pos-1]+square*sn;
    }
    Phase result=input.circle[index&63]*Phase{(I(1)+square*sn)*center,I(1)+square*cs};
    return {result.sn+sym(error),result.cs+sym(error)};
}
inline I widen(I val,double width){I out=val+sym(width);return {max(-1.,out.lo),min(1.,out.hi)};}
inline Phase spread(Phase val,double width){return {widen(val.sn,width),widen(val.cs,width)};}
inline Phase power7(Phase val){Phase square=val*val;return (square*square)*(square*val);}
struct Point {I horizontal,vertical,angle;};
using Points=array<Point,3>;
Points positions(const Box& box){return {{{0,0,box[3]},{box[0],0,box[4]},{box[1],box[2],box[5]}}};}
using Width=array<double,6>;
struct Jet {
    I value=0; Box grad{}; double loss=0;
    double lower(const Width& half)const{
        double cost=loss;
        for(int pos=0;pos<6;pos++) cost=add(cost,mul(grad[pos].mag(),half[pos]));
        return -add(-value.lo,cost);
    }
};
void translate(Box& grad,int body,I dx,I dy){
    if(body) grad[body-1]=grad[body-1]+dx;
    if(body==2) grad[2]=grad[2]+dy;
}
double rectangle(I radius,I angle,bool upper){
    if(radius.hi<input.rb[0] || angle.lo>0) return 0;
    double best=upper?0:1;
    for(int row=0;row<29;row++){
        double start=input.rb[row],end=input.rb[row+1];
        if(radius.lo>end || radius.hi<start) continue;
        I scale=inv(I(end)-start);
        for(int col=0;col<20;col++){
            double bottom=input.cb[col],top=input.cb[col+1];
            if(angle.lo>top || angle.hi<bottom) continue;
            I across=inv(I(top)-bottom);
            for(double dist:{max(start,radius.lo),min(end,radius.hi)}){
                I weight=(I(dist)-start)*scale;
                I low=(I(1)-weight)*input.nodes[row][col]+weight*input.nodes[row+1][col];
                I high=(I(1)-weight)*input.nodes[row][col+1]+weight*input.nodes[row+1][col+1];
                for(double alpha:{max(bottom,angle.lo),min(top,angle.hi)}){
                    I value=low+(high-low)*((I(alpha)-bottom)*across);
                    best=upper?max(best,value.hi):min(best,value.lo);
                }
            }
        }
    }
    return !upper && (best==1 || radius.lo<input.rb[0])?0:best;
}
double budget(const Box& box,I left,I right,I apex){
    I dist=box[0],horiz=box[1];
    I top=apex*inv(left*right);
    double extra=top.hi<0?-rectangle(dist,top,false):rectangle(dist,{-top.hi,0},true);
    extra=add(extra,rectangle(left,{-((dist-horiz)*inv(right)).hi,0},true));
    extra=add(extra,rectangle(right,{-(horiz*inv(left)).hi,0},true));
    return add(input.target,extra);
}
struct Radial {I value,slope,accel;};
Radial evaluate(const Term& term,I arg){
    const I *coef=term.poly;
    I square=sq(arg);
    I value=coef[0]+arg*coef[1]+(square*2-1)*coef[2]+arg*(square*4-3)*coef[3];
    I slope=(coef[1]+arg*4*coef[2]+(square*12-3)*coef[3])*input.scale;
    return {value,slope,(coef[2]*4+arg*24*coef[3])*sq(input.scale)};
}
void edge(Jet& jet,I& natural,Box& slopes,const Points& mid,const Points& full,const Width& half,int first,I radius){
    int last=(first+1)%3;
    I dx=mid[last].horizontal-mid[first].horizontal,dy=mid[last].vertical-mid[first].vertical;
    I size=length(sq(dx)+sq(dy)),recip=inv(size);
    Phase frame=power7({-dy*recip,dx*recip});
    Phase left=trig(mid[first].angle*7)*frame,right=trig(mid[last].angle*7)*frame;
    Phase right2=right*right;
    Phase alpha[3]={Phase{0,1},left,left*left};
    Phase beta[5]={{-right2.sn,right2.cs},{-right.sn,right.cs},{0,1},right,right2};
    I arg=(size-2-input.cosine)*input.scale,span=(radius-2-input.cosine)*input.scale;
    I wideX=full[last].horizontal-full[first].horizontal,wideY=full[last].vertical-full[first].vertical;
    double hx=first==0?half[0]:first==1?add(half[0],half[1]):half[1];
    double hy=first?half[2]:0;
    double radial=divide(add(mul(wideX.mag(),hx),mul(wideY.mag(),hy)),radius.lo);
    double spin=divide(add(mul(wideX.mag(),hy),mul(wideY.mag(),hx)),sq(radius).lo);
    double widths[4]={radial,half[first+3],half[last+3],spin};
    I slope=0,firstSpin=0,lastSpin=0,wideSlope=0,wideSpin=0,hessian[4][4]{};
    I wideFirst=0,wideLast=0;
    for(const Term& term:input.terms){
        double freq[4]={0,term.left,term.right,-(term.left+term.right)};
        Phase phase=alpha[int(term.left)/7]*beta[2+int(term.right)/7];
        double variation=0;
        for(int pos=1;pos<4;pos++) variation=add(variation,mul(abs(freq[pos]),widths[pos]));
        Phase range=spread(phase,variation);
        Radial center=evaluate(term,arg),wide=evaluate(term,span);
        I angular=center.value*phase.cs,amplitude=wide.value*range.sn;
        natural=natural+amplitude;
        jet.value=jet.value+center.value*phase.sn;
        slope=slope+center.slope*phase.sn;
        firstSpin=firstSpin+angular*term.left;
        lastSpin=lastSpin+angular*term.right;
        wideSlope=wideSlope+wide.slope*range.sn;
        wideSpin=wideSpin+wide.value*range.cs*freq[3];
        wideFirst=wideFirst+wide.value*range.cs*term.left;
        wideLast=wideLast+wide.value*range.cs*term.right;
        hessian[0][0]=hessian[0][0]+wide.accel*range.sn;
        for(int row=1;row<4;row++){
            hessian[0][row]=hessian[0][row]+wide.slope*range.cs*freq[row];
            for(int col=row;col<4;col++) hessian[row][col]=hessian[row][col]-amplitude*(freq[row]*freq[col]);
        }
    }
    hessian[3][3]=hessian[3][3]+wideSlope*radius;
    hessian[0][3]=hessian[0][3]-wideSpin*inv(radius);
    for(int row=0;row<4;row++) for(int col=row;col<4;col++){
        I val=hessian[row][col];
        double cost=row==col?mul(.5,max(0.,-val.lo)):val.mag();
        jet.loss=add(jet.loss,mul(cost,mul(widths[row],widths[col])));
    }
    I along=slope*recip,across=-(firstSpin+lastSpin)*sq(recip);
    I horizontal=along*dx-across*dy,vertical=along*dy+across*dx;
    translate(jet.grad,first,-horizontal,-vertical);
    translate(jet.grad,last,horizontal,vertical);
    jet.grad[first+3]=jet.grad[first+3]+firstSpin;
    jet.grad[last+3]=jet.grad[last+3]+lastSpin;
    I radialPart=wideSlope*inv(radius),angularPart=wideSpin*inv(sq(radius));
    I gx=wideX*radialPart-wideY*angularPart,gy=wideY*radialPart+wideX*angularPart;
    translate(slopes,first,-gx,-gy);
    translate(slopes,last,gx,gy);
    slopes[first+3]=slopes[first+3]+wideFirst;
    slopes[last+3]=slopes[last+3]+wideLast;
}
struct Axis {
    int owner,other,edge,vertex;
    Phase normal,relative;
    I projection,gap;
};
struct Witness {int owner,other,side,vertex,kind; double weight;};
thread_local Witness candidates[45],accepted[45];
thread_local int used,chartIndex;
bool sampling=false;
struct Pair {
    Axis axes[14]; int count=0,unique=-1;
};
Phase rotations[7];
bool separate(Pair& pair,const Points& mid,const Points& full,const Width& half,int first){
    for(int turn=0;turn<2;turn++){
        int owner=(first+turn)%3,other=(first+1-turn)%3;
        I dx=full[other].horizontal-full[owner].horizontal,dy=full[other].vertical-full[owner].vertical;
        Phase normal=trig(mid[owner].angle+input.pi7);
        Phase phase=trig(mid[other].angle-mid[owner].angle-input.pi7);
        double narrow=half[3+owner],wide=add(narrow,half[3+other]);
        int best=0; Phase relative[7]; double support=1;
        for(int step=0;step<7;step++){
            relative[step]=phase*rotations[step];
            if(relative[step].cs.hi<relative[best].cs.hi) best=step;
            support=min(support,add(relative[step].cs.hi,wide));
        }
        for(int side=0;side<7;side++){
            Phase direction=normal*rotations[side],range=spread(direction,narrow);
            I projection=range.cs*dx+range.sn*dy;
            int index=turn*7+side;
            pair.axes[index]={owner,other,side,(side+best)%7,direction,relative[best],projection,projection+widen(relative[best].cs,wide)-input.cosine};
            if(add(projection.hi,support)>=input.cosine.lo){pair.count++;pair.unique=index;}
        }
    }
    return pair.count!=0;
}
Jet constraint(const Axis& axis,const Points& mid,const Width& half){
    int owner=axis.owner,other=axis.other;
    I dx=mid[other].horizontal-mid[owner].horizontal,dy=mid[other].vertical-mid[owner].vertical;
    auto [sn,cs]=axis.normal;
    Jet result;
    result.value=cs*dx+sn*dy+axis.relative.cs-input.cosine;
    translate(result.grad,owner,-cs,-sn);
    translate(result.grad,other,cs,sn);
    result.grad[3+owner]=cs*dy-sn*dx+axis.relative.sn;
    result.grad[3+other]=-axis.relative.sn;
    double spin=half[3+owner],diff=add(spin,half[3+other]);
    double hx=add(owner?half[owner-1]:0,other?half[other-1]:0),hy=owner==2||other==2?half[2]:0;
    double cross=add(mul(hx,widen(sn,spin).mag()),mul(hy,widen(cs,spin).mag()));
    double rot=mul(max(0.,-axis.projection.lo),mul(spin,spin));
    result.loss=add(mul(spin,cross),mul(.5,add(rot,mul(diff,diff))));
    return result;
}
bool dual(const Jet& jet,const Jet* constraints,int count,const Width& half,double target){
    if(!count) return false;
    double weights[45]{},residual[6];
    for(int pos=0;pos<6;pos++) residual[pos]=jet.grad[pos].mid();
    for(int sweep=0;sweep<6;sweep++){
        for(int index=0;index<count;index++){
            const Jet& gap=constraints[index];
            double dot=0,norm=0;
            for(int pos=0;pos<6;pos++){
                double entry=gap.grad[pos].mid();
                dot+=residual[pos]*entry; norm+=entry*entry;
            }
            double next=max(0.,weights[index]+dot/max(norm,1e-20));
            if(!isfinite(next) || next>100) return false;
            for(int pos=0;pos<6;pos++) residual[pos]-=(next-weights[index])*gap.grad[pos].mid();
            weights[index]=next;
        }
        if(sweep!=0 && sweep!=5) continue;
        Jet bound=jet;
        for(int index=0;index<count;index++) if(weights[index]>0){
            const Jet& gap=constraints[index]; double weight=weights[index];
            bound.value=bound.value-gap.value*weight;
            bound.loss=add(bound.loss,mul(gap.loss,weight));
            for(int pos=0;pos<6;pos++) bound.grad[pos]=bound.grad[pos]-gap.grad[pos]*weight;
        }
        if(bound.lower(half)>=target){
            if(sampling) for(int index=0;index<count;index++) if(weights[index]>0){
                accepted[used]=candidates[index];accepted[used++].weight=weights[index];
            }
            return true;
        }
    }
    return false;
}
bool chart(const Box& box){
    auto [dist,horiz,height,first,middle,last]=box;
    Phase turn=trig(-middle-input.pi7*4);
    Box point={turn.cs*(horiz-dist)-turn.sn*height-1-input.cosine,turn.sn*(horiz-dist)+turn.cs*height,last-middle,
               -turn.cs*dist-input.ax,-turn.sn*dist-input.ay,first-middle-input.pi7};
    for(int pos:{2,5}) point[pos]=point[pos]-input.pi7*(2*round(point[pos].mid()/.8976));
    for(I coord:point) if(coord.mag()>.031) return false;
    auto& charts=input.charts;
    double key=0;
    for(int pos=0;pos<6;pos++) key+=charts[0].jac[5][pos]*point[pos].mid();
    int index=lower_bound(charts,charts+1530,key,[](const Chart& record,double val){return record.key<val;})-charts;
    for(int choice=max(0,index-1);choice<min(index+1,1530);choice++){
        const Chart& record=charts[choice];
        bool ok=true;
        for(auto& row:record.jac){
            I sum=0;
            for(int pos=0;pos<6;pos++) sum=sum+(point[pos]-record.center[pos])*row[pos];
            if(sum.mag()>record.eta){ok=false;break;}
        }
        if(!ok) continue;
        Points bodies={{{0,0,0},{1+input.cosine+point[0],point[1],point[2]},
                       {input.ax+point[3],input.ay+point[4],input.pi7+point[5]}}};
        for(auto& contact:input.contacts){
            Point owner=bodies[int(contact[0])],other=bodies[int(contact[1])];
            Phase direction=trig(owner.angle+input.pi7*(2*contact[3]+1));
            I phase=other.angle-owner.angle+input.pi7*(2*contact[2]-2*contact[3]-1);
            I gap=direction.cs*(other.horizontal-owner.horizontal)+direction.sn*(other.vertical-owner.vertical)+trig(phase).cs-input.cosine;
            if(gap.hi>record.eta){ok=false;break;}
        }
        if(ok){chartIndex=choice; return true;}
    }
    return false;
}
enum Result {infeasible,firstBound,secondBound,forced,slab,localChart,split,stuck};
Result classify(const Box& box,bool mainMode,int& axis,double& cut){
    used=0;chartIndex=-1;
    auto [dist,horiz,height,angle0,angle1,angle2]=box;
    I height2=sq(height),left2=sq(horiz)+height2,right2=sq(dist-horiz)+height2;
    I apex=height2-horiz*(dist-horiz);
    if(horiz.lo*2>dist.hi) return infeasible;
    if(min(left2.hi,right2.hi)<(sq(input.cosine)*4).lo || max(left2.lo,right2.lo)>sq(dist).hi ||
       (mainMode && apex.hi<0) || (left2*right2).lo>(height2*16).hi) return infeasible;
    Box center; Width half; axis=0;
    for(int pos=0;pos<6;pos++){
        double middle=box[pos].mid(); center[pos]=middle;
        half[pos]=box[pos].rad(middle);
        if(half[pos]>half[axis]) axis=pos;
    }
    cut=center[axis].lo;
    Points mid=positions(center),full=positions(box);
    Pair pairs[3];
    for(int pos=0;pos<3;pos++) if(!separate(pairs[pos],mid,full,half,pos)) return infeasible;
    if(mainMode && half[axis]<.00005 && chart(box)) return localChart;
    I left=length(left2),right=length(right2);
    double target=mainMode?input.target:budget(box,left,right,apex);
    I natural=dist*height*.5;
    Jet jet;
    jet.value=center[0]*center[2]*.5;
    jet.grad[0]=center[2]*.5; jet.grad[2]=center[0]*.5;
    jet.loss=mul(.5,mul(half[0],half[2]));
    Jet mean;
    mean.grad[0]=height*.5;mean.grad[2]=dist*.5;
    edge(jet,natural,mean.grad,mid,full,half,0,dist);
    edge(jet,natural,mean.grad,mid,full,half,1,right);
    edge(jet,natural,mean.grad,mid,full,half,2,left);
    mean.value=jet.value;
    if(natural.lo>=target || mean.lower(half)>=target) return firstBound;
    if(jet.lower(half)>=target) return secondBound;
    Jet constraints[45]; int count=0;
    auto include=[&](const Axis& axisData,int kind){
        if(sampling) candidates[count]={axisData.owner,axisData.other,axisData.edge,axisData.vertex,kind,0};
        constraints[count++]=constraint(axisData,mid,half);
    };
    for(auto& pair:pairs) if(pair.count==1) include(pair.axes[pair.unique],0);
    if(dual(jet,constraints,count,half,target)) return forced;
    int previous=count;
    for(auto& pair:pairs) for(int index=0;index<14;index++){
        const Axis& candidate=pair.axes[index];
        if((pair.count==1 && index==pair.unique) || candidate.gap.hi<0 || candidate.gap.lo>.03) continue;
        bool valid=true;
        double variation=add(half[candidate.owner+3],half[candidate.other+3]);
        for(int step=1;step<7;step++){
            int other=index/7*7+(index+step)%7;
            I cs=(candidate.relative*rotations[7-step]).cs;
            if(add(pair.axes[other].projection.hi,add(cs.hi,variation))>=input.cosine.lo){valid=false;break;}
        }
        if(valid) include(candidate,1);
    }
    if(count>previous && dual(jet,constraints,count,half,target)) return slab;
    if(half[axis]<1e-10 || cut<=box[axis].lo || cut>=box[axis].hi) return stuck;
    return split;
}
struct alignas(64) Counts {long long values[8];};
Counts counters[256];
int quotas[6];
void report(const Box& box,bool mainMode,Result result){
    printf("%d %d %d",mainMode,result,chartIndex);
    for(I coord:box) printf(" %a %a",coord.lo,coord.hi);
    for(int pos=0;pos<used;pos++){
        auto item=accepted[pos];
        printf(" %d %d %d %d %d %a",item.owner,item.other,item.side,item.vertex,item.kind,item.weight);
    }
    puts("");
}
void sample(Box box,bool mainMode){
    if(none_of(quotas,quotas+6,[](int remaining){return remaining>0;})) return;
    int axis;double cut;
    Result result=classify(box,mainMode,axis,cut);
    if(result==split){
        Box right=box;right[axis].lo=cut;box[axis].hi=cut;
        sample(box,mainMode);sample(right,mainMode);
    }else if(result<split && quotas[result]>0){
        quotas[result]--;report(box,mainMode,result);
    }
}
void probe(Box box,bool mode){
    int axis;double cut;
    Result result=classify(box,mode,axis,cut);
    report(box,mode,result);
    if(result==split){
        Box right=box; right[axis].lo=cut; box[axis].hi=cut;
        probe(box,mode);probe(right,mode);
    }
}
int diagnostics(const char* option){
    sampling=true;
    if(!strcmp(option,"--samples")){
        for(const char* name:{"main_k6","obt_k31","main_k38","main_k39h"}){
            bool charts=!strcmp(name,"main_k39h");
            for(int pos=0;pos<5;pos++) quotas[pos]=charts?0:(name[0]=='o'?5001:2500);
            quotas[5]=charts?10001:0;
            for(auto& region:input.regions) if(!strcmp(name,region.name)) sample(region.box,name[0]=='m');
            for(int remaining:quotas) assert(remaining==0);
        }
        return 0;
    }
    if(!strcmp(option,"--boxes")){
        int mode; Box box;
        while(scanf("%d",&mode)==1){
            for(I& coord:box) if(scanf("%la%la",&coord.lo,&coord.hi)!=2) return 2;
            probe(box,mode);
        }
        return 0;
    }
    if(!strcmp(option,"--primitives")){
        I left,right;
        while(fread(&left,sizeof(I),1,stdin)==1){
            if(fread(&right,sizeof(I),1,stdin)!=1) return 2;
            Phase phase=trig(left);
            I values[]={left+right,left-right,left*right,sq(left),inv(right),length(right),phase.sn,phase.cs};
            if(fwrite(values,sizeof(values),1,stdout)!=1) return 2;
        }
        return 0;
    }
    return 2;
}
atomic<int> pending{0};
void visit(Box box,bool mainMode,int depth){
    int axis; double cut;
    Result result=classify(box,mainMode,axis,cut);
    counters[omp_get_thread_num()].values[result]++;
    if(result==stuck){
        #pragma omp critical
        {
            for(I coord:box) fprintf(stderr,"%a %a ",coord.lo,coord.hi);
            fprintf(stderr,"\n"); fflush(stderr); abort();
        }
    }
    if(result!=split) return;
    Box right=box; right[axis].lo=cut; box[axis].hi=cut;
    if(depth%4==0 && pending.load()<128){
        pending++;
        #pragma omp task firstprivate(right,mainMode,depth)
        {visit(right,mainMode,depth+1); pending--;}
    }else visit(right,mainMode,depth+1);
    visit(box,mainMode,depth+1);
}
int main(int argc,char** argv){
    FILE* file=fopen("inputs.bin","rb");
    if(!file || fread(&input,sizeof(input),1,file)!=1 || fgetc(file)!=EOF) return 2;
    fclose(file); rounding();
    for(int step=0;step<7;step++) rotations[step]=trig(input.pi7*(2*step));
    if(argc==2 && argv[1][0]=='-') return diagnostics(argv[1]);
    assert(omp_get_max_threads()<=256);
    puts("root,nodes,infeasible,first,second,dual,slab,chart,split,stuck,open,seconds");
    int finished=0;
    for(auto& region:input.regions){
        bool selected=argc==1;
        for(int pos=1;pos<argc;pos++) if(!strcmp(region.name,argv[pos])) selected=true;
        if(!selected) continue;
        fprintf(stderr,"Start %s\n",region.name);
        double start=omp_get_wtime(); memset(counters,0,sizeof(counters));
        #pragma omp parallel
        {
            rounding();
            #pragma omp barrier
            #pragma omp single
            visit(region.box,region.name[0]=='m',0);
        }
        Counts total{}; long long nodes=0;
        for(auto& counter:counters) for(int pos=0;pos<8;pos++){
            total.values[pos]+=counter.values[pos];nodes+=counter.values[pos];
        }
        assert(pending==0 && nodes==2*total.values[split]+1 && !total.values[stuck]);
        printf("%s,%lld",region.name,nodes);
        for(auto value:total.values) printf(",%lld",value);
        printf(",0,%.6f\n",omp_get_wtime()-start); fflush(stdout); finished++;
    }
    return finished==(argc==1?99:argc-1)?0:1;
}
