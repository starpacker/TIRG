#include <fstream>
#include <iostream>
#include <iomanip>
#include <limits>
#include <cfenv>
#include <cassert>
using namespace std;
int main(){assert(numeric_limits<long double>::digits>=64 && numeric_limits<long double>::is_iec559 && fegetround()==FE_TONEAREST);ifstream in("MH_LOCAL5_W.txt");int n;in>>n;for(int i=0;i<n;i++){int a[7];for(int j=0;j<7;j++)in>>a[j];long double c;in>>c;assert(in);cout<<hexfloat<<setprecision(30)<<c<<"\n";}}
