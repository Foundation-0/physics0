#define _POSIX_C_SOURCE 200809L
#include "common.h"
#include "kepler.h"
#include "lift.h"
#include "solar.h"
#include "fields.h"
#include "convergence.h"
int main(int argc,char **argv){
    const char *mode=argc==1?"all":argv[1];
    if(argc>2 || (strcmp(mode,"all") && strcmp(mode,"kepler") && strcmp(mode,"solar") && strcmp(mode,"fields") && strcmp(mode,"eccentric") && strcmp(mode,"refine") && strcmp(mode,"lift") && strcmp(mode,"pilot") && strcmp(mode,"convergence") && strcmp(mode,"repeats"))){
        fprintf(stderr,"usage: %s [all|kepler|solar|fields|eccentric|refine|lift|pilot|convergence|repeats]\n",argv[0]); return 2;
    }
    int all=!strcmp(mode,"all");
    if(all||!strcmp(mode,"repeats")) repeat_gravity();
    if(all||!strcmp(mode,"refine")) refine();
    if(all||!strcmp(mode,"lift")) lift();
    if(all||!strcmp(mode,"convergence")) convergence();
    if(all||!strcmp(mode,"kepler")) kepler(0);
    else if(!strcmp(mode,"pilot")) kepler(1);
    if(all||!strcmp(mode,"eccentric")) eccentric();
    if(all||!strcmp(mode,"solar")) solar();
    if(all||!strcmp(mode,"fields")) fields();
    return 0;
}
