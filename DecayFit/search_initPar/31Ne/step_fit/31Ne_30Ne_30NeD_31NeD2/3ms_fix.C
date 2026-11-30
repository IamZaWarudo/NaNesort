

#include<cstdio>
#include<TGraph.h>
#include<TGraphErrors.h>

double R = 0.02; //ratio of activity 30Na(31Ne/30Ne) 

//================================= Fitting Model ==================================//

// simple exponential function;
// par[0]: constant scaling factor
// par[1]: tau (halflife)
// dim[0]: x value - time 
double MYExp(double *x, double *par){

  double lam1 = 0.693/par[1];
  return par[0]*TMath::Exp(-lam1*x[0]);

}

// Calculate activity of one decay = lambda *N(t);
// N(t) is calculated by Bateman equation;
// n = isotope number(parent = 1, daughter = 2, granddaughter = 3);
// when n = 1, return exponential function par[0]*exp(-lam1*x[0])
// par[0] = particle[n] activity;par[i] = half-life of particle_i(i>0)
double Bateman(double *x, double *par, int n=1){
  double mul = 1;
  double sum = 0;
  for(int i=1;i<=n;i++){
    double lami = 0.693/par[i];
    if(i>=2 && (i<=n-1)) mul = mul*lami;
    double denominator = 1;
    for(int j=1;j<=n;j++){
      if(j==i) continue;
      double lamj = 0.693/par[j];
      denominator = denominator * (lamj - lami);
    }
    sum += TMath::Exp(-lami*x[0])/denominator; 
  }
  if(n==1) return par[0]*mul*sum;
  return (0.693/par[n])*(par[0]*mul*sum);
}


// sum of activities for a decay chain;
// n =  # of isotopes decay in this decay chain;
// # of par = n+1(n half-lifes + 1 parent activity);
// par[0] = the only one activity for each chain
double sum_Bateman(double *x, double *par, int n){
  double sum = 0;
  for(int i=1;i<=n;i++){
    sum += Bateman(x,par,i);
  }
  return sum;
}

//Eventual Fitting Model
//Example: 2 decay paths: 32Na->32Mg->32Al & 32Na->31Mg
//two bg: constant + exp bg
//============= constant + exp(bg) + exp(31Ne) + exp(30Ne) =============//
double MyFit1(double *x, double *par){

  //par[0]: constant bg;
  //par[1]: A_(exp_bg);
  //par[2]: t1/2(exp_bg);
  //par[3]: A_(31Ne);
  //par[4]: t1/2_(31Ne);
  //par[5]: A_(30Ne);
  //par[6]: t1/2_(30Ne)
  //par[7]: t1/2_(30Na);
  //par[8]: t1/2_(29Na);
  //par[9]: br_(30Ne_bn);
  //par[10]:t1/2_(31Na);
  

  double bg = par[0] + par[1]*TMath::Exp(-0.693/par[2]*x[0]);
  double par1[2];   //31Ne
  double par2[2];   //30Ne
  double par30[3];  //30Na(<-30Ne);
  double par40[3];  //29Na(<-30Ne);
  double par5[3];   //31Na(<-31Ne);
  double par31[3];  //30Na(<-31Ne);

  // 31Ne
  par1[0] = par[3]; //A_(31Ne) 
  par1[1] = par[4]; //t1/2(31Ne)

  // 30Ne
  par2[0] = par[5]; //A_(30Ne)
  par2[1] = par[6]; //t1/2(30Ne)

  //30Na <- 30Ne
  par30[0] = (1-par[9])*par[5]; //A_(30Na)
  par30[1] = par[6]; //t1/2(30Ne)
  par30[2] = par[7]; //t1/2(30Na)

  //29Na <- 30Ne
  par40[0] = par[9]*par[5]; //A_(29Na)
  par40[1] = par[6]; //t1/2(30Ne)
  par40[2] = par[8]; //t1/2(29Na)

  //30Na <- 31Ne
  par31[0] = R*(1-par[9])*par[5]; //A_(30Na)
  par31[1] = par[4]; //t1/2(31Ne)
  par31[2] = par[7]; //t1/2(30Na)

  //31Na <- 31Ne
  par5[0] = par[3] - R*(1-par[9])*par[5]; //A_(31Ne)
  par5[1] = par[4]; //t1/2(31Ne)
  par5[2] = par[10];//t1/2(31Na)

  double value = bg
               + Bateman(x,par1,1)        // 31Ne
               + Bateman(x,par2,1)        // 30Ne
               + Bateman(x,par30,2)       // 30Na <- 30Ne
               + Bateman(x,par40,2)       // 29Na <- 30Ne
               + Bateman(x, par5,2)       // 31Na <- 31Ne
               + Bateman(x, par31,2);     // 30Na <- 31Ne

  return value;

}


//================================== Math model for fitting plot =================================//
//par[0] = 0 => bg plot;
//par[0] >=0 => the value of par[0] = isotope number (parent=1, daughter=2, granddaughter=3)
double Draw_fit(double *x, double *par){
  double sum = 0;

  //if(par[0]==0) sum = par[1]*(1 + par[2]*x[0] + par[3]*x[0]*x[0]);
  if(par[0]==0) sum = par[1]+ par[2]*(0+TMath::Exp(-0.693/par[3]*x[0]));
  else sum = par[1] + par[2]*Bateman(x,par+3,par[0]);
  
  return sum;
}



//================================== Convert TH1D to TGraphErrors =========================================================//

TGraph *convert_th1_tgr(TH1D *th1, int binnum){

  TGraphErrors *gr = 0;
  std::vector<double> myx;
  std::vector<double> myy;
  std::vector<double> mydx;
  std::vector<double> mydy;
  for(int i=1;i<=binnum;i++){ //i=2 to skip 1st bin
    myx.push_back(th1->GetBinCenter(i));
    myy.push_back(th1->GetBinContent(i));
    mydx.push_back(0);                    // X-error
    mydy.push_back(sqrt(myy.back()));     // Y-error
  }
  gr = new TGraphErrors(myx.size(),
      &myx[0],
      &myy[0],
      &mydx[0],
      &mydy[0]);

  return gr;
}

//===================== return fitting parameters with min chi2 =================================//
std::pair<std::vector<double>, std::vector<double>> searchinitPar(TH1D *hist, int rebin=1, int binnum=-1, double chi2_min=2., double fixp=-1.0){

  std::pair<std::vector<double>,std::vector<double>> presult;

  TH1D *th1 = (TH1D *)hist->Clone("th1");
  th1->Rebin(rebin);
  int nbins = th1->GetNbinsX();
  if(binnum<0) binnum = nbins;
  TGraph *gr = convert_th1_tgr(th1, binnum);
  double Ymax = th1->GetMaximum();
  double Ymin = th1->GetMinimum();
  
  int npar = 11;
  double p[npar];
  p[0] = 200*rebin/20.;  // constant bg
  p[1] = 800*rebin/20.;  // A_(exp bg)
  p[2] = 200;            // t1/2(exp bg)
  p[3] = 250*rebin/10.;  // A_(31Ne)
  p[4] = 2.2;            // t1/2_(31Ne)
  p[5] = 3000*rebin/20.; // A_(30Ne)
  p[6] = 7.4;            // t1/2_(30Ne);
  p[7] = 48;             // t1/2_(30Na);
  p[8] = 44.1;           // t1/2_(29Na);
  p[9] = 0.1190053;      // br_(30Ne_bn);
  p[10]= 17.4;           // t1/2_(31Na);

  TF1 *fx = new TF1("fx", MyFit1, 0, binnum*rebin/10, npar);
  fx->SetLineColor(kRed);
  fx->SetLineWidth(2);
  fx->SetParName(0, "const bg");
  fx->SetParName(1, "A(exp_bg)");
  fx->SetParName(2, "t1/2(exp_bg)");
  fx->SetParName(3, "A(31Ne)");
  fx->SetParName(4, "t1/2(31Ne)");
  fx->SetParName(5, "A(30Ne)");
  fx->SetParName(6, "t1/2(30Ne)");
  fx->SetParName(7, "t1/2(30Na)");
  fx->SetParName(8, "t1/2(29Na)");
  fx->SetParName(9, "br(30Ne_bn)");
  fx->SetParName(10,"t1/2(31Na)");

  for(int i=0;i<npar;i++){
    fx->SetParameter(i,p[i]);
  }
  fx->SetParLimits(0, 0,Ymax);    // constant bg
  fx->SetParLimits(1, 0,Ymax);    // A_(exp bg)
  fx->SetParLimits(2, 1e2,1e4);    // t1/2(exp bg)
  fx->SetParLimits(3, 0,Ymax);    // A_(31Ne)
  fx->SetParLimits(4, 1.7,3.7);   // t1/2_(31Ne)
  fx->SetParLimits(5, 0,Ymax);    // A_(30Ne)
  fx->FixParameter(4,3.0);        // t1/2_(31Ne);
  fx->FixParameter(7,48);         // t1/2_(30Na);
  fx->FixParameter(8,44.1);       // t1/2_(29Na);
  fx->FixParameter(9,0.126); // br_(30Ne_bn);
  fx->FixParameter(10,17.4);      // t1/2_(31Na);

  if(fixp<0){
    fx->FixParameter(6,7.5);        // t1/2_(30Ne);
  }else{
    fx->FixParameter(6,fixp);        // t1/2_(30Ne);
  }

  gr->Fit(fx); 
  double chi2 = fx->GetChisquare();
  double ndf = fx->GetNDF();
  for(int i=0;i<npar;i++){
    presult.first.push_back(fx->GetParameter(i));
  }

  int iteration=0;
  double A1 = presult.first[3];
  double A0 = presult.first[5];
  double BR = (1-presult.first[9])*A0*R/A1;
  while(chi2>0 || BR>=1){
    for(int ipar=0;ipar<npar;ipar++){
      fx->SetParameter(ipar,presult.first[ipar]);
    }
    gr->Fit(fx);

    double test_chi2 = fx->GetChisquare();
    test_chi2 = test_chi2/ndf;

    A1 = presult.first[3];
    A0 = presult.first[5];
    BR = (1-presult.first[9])*A0*R/A1;
   
    if((BR<1 && ((fabs(test_chi2-1) < fabs(chi2-1)) && test_chi2<chi2_min && test_chi2>0.9)) || iteration>2e2){
      printf("chi2 = %f\n", test_chi2);
      presult.first.clear();
      presult.second.clear();
      for(int i=0;i<npar;i++){
        presult.first.push_back(fx->GetParameter(i));
        presult.second.push_back(fx->GetParError(i));
        printf("%s = %f\n", fx->GetParName(i),presult.first[i]);
      }
// add one more element in presult.first : chi2 !!!! 
// rememeber -1 in HLFit(); int npar = p.first.size()-1!!!
      presult.first.push_back(test_chi2);
//=================================================//
      break;
    }

    chi2 = test_chi2;
    iteration++;
  }
 
  double N1 = A1/(rebin/10.)/(0.693/presult.first[4]);
  double N0 = A0/(rebin/10.)/(0.693/presult.first[6]);
  printf("\nN0(31Ne) = %f\n",N1);
  printf("N0(31Ne) = %f\n",N0);
  printf("br(31Ne_bn) = %f\n",BR);
  return presult;

}


//===================== Draw indivadual isotope decay cruve ===================================//
void HLFit(TH1D *hist, int rebin=1, int binnum=-1, double chi2_min=2){
 
  std::pair<std::vector<double>, std::vector<double>> p = searchinitPar(hist, rebin, binnum, chi2_min);
  int npar = p.first.size()-1;
  TH1D *th1 = (TH1D *)hist->Clone("th1");
  th1->Rebin(rebin);
  double Ymax = th1->GetMaximum();
  double Ymin = th1->GetMinimum();
  int nbins = th1->GetNbinsX();
  if(binnum<0) binnum = nbins;
  if(binnum>nbins) { printf("WARNING: Fitting range is beyond the histogram!!!\n"); }

  TGraph *gr = convert_th1_tgr(th1, binnum);
  TF1 *fx = new TF1("fx",MyFit1,0,binnum*rebin/10,npar);
  for(int i=0;i<npar;i++){
    fx->SetParameter(i,p.first[i]);
  }
  fx->SetLineColor(kRed);
  fx->SetLineWidth(2);
  gr->GetListOfFunctions()->Add(fx);


  //==================== Draw ================//
  TF1 *f0 = new TF1("f0", "[0]", 0, binnum*rebin/10);         // constant bg
  f0->SetParameter(0,fx->GetParameter(0));

  TF1 *f1 = new TF1("f1", Draw_fit, 0, binnum*rebin/10, 4);    // toatl bg
  f1->SetParameter(0,0);
  f1->SetParameter(1,fx->GetParameter(0));                    // constant bg
  f1->SetParameter(2,fx->GetParameter(1));                    // A_(exp_bg)
  f1->SetParameter(3,fx->GetParameter(2));                    // t1/2_(exp_bg)

  double vshift = fx->GetParameter(0);
  TF1 *f2 = new TF1("f2", Draw_fit, 0, binnum*rebin/10, 5);   // 31Ne
  f2->SetParameter(0,1);
  f2->SetParameter(1,vshift);                                 // constant bg     
  f2->SetParameter(2,1);                                      // br
  f2->SetParameter(3,fx->GetParameter(3));                    // A_(31Ne)
  f2->SetParameter(4,fx->GetParameter(4));                    // A_(31Ne)

  TF1 *f3 = new TF1("f3", Draw_fit, 0, binnum*rebin/10, 5);   // 30Ne
  f3->SetParameter(0,1);
  f3->SetParameter(1,vshift);                                 // constant bg     
  f3->SetParameter(2,1);                                      // br
  f3->SetParameter(3,fx->GetParameter(5));                    // A_(30Ne)
  f3->SetParameter(4,fx->GetParameter(6));                    // t1/2_(30Ne)

  TF1 *f4 = new TF1("f4", Draw_fit, 0, binnum*rebin/10, 6);   // 30Na <- 30Ne
  f4->SetParameter(0,2);
  f4->SetParameter(1,vshift);                                 // constant bg     
  f4->SetParameter(2,(1-fx->GetParameter(9)));                // br
  f4->SetParameter(3,fx->GetParameter(5));                    // A_(30Ne)
  f4->SetParameter(4,fx->GetParameter(6));                    // t1/2_(30Ne)
  f4->SetParameter(5,fx->GetParameter(7));                    // t1/2_(30Na)

  TF1 *f5 = new TF1("f5", Draw_fit, 0, binnum*rebin/10, 6);   // 30Na <- 30Ne
  f5->SetParameter(0,2);
  f5->SetParameter(1,vshift);                                 // constant bg     
  f5->SetParameter(2,fx->GetParameter(9));                    // br
  f5->SetParameter(3,fx->GetParameter(5));                    // A_(30Ne)
  f5->SetParameter(4,fx->GetParameter(6));                    // t1/2_(30Ne)
  f5->SetParameter(5,fx->GetParameter(8));                    // t1/2_(29Na)

  TF1 *f6 = new TF1("f6", Draw_fit, 0, binnum*rebin/10, 6);   // 31Na <- 31Ne
  f6->SetParameter(0,2);
  f6->SetParameter(1,vshift);                                 // constant bg     
  f6->SetParameter(2,(1-fx->GetParameter(11)));               // br
  f6->SetParameter(3,fx->GetParameter(3));                    // A_(31Ne)
  f6->SetParameter(4,fx->GetParameter(4));                    // t1/2_(31Ne)
  f6->SetParameter(5,fx->GetParameter(10));                   // t1/2_(31Na)

  f0->SetLineWidth(3);
  f0->SetTitle("flat bg");
  f1->SetLineColor(kBlue);
  f1->SetLineWidth(3);
  f1->SetTitle("bg");
  f2->SetLineColor(kGreen);
  f2->SetLineWidth(3);
  f2->SetTitle("31Ne");
  f3->SetLineColor(kViolet);
  f3->SetLineWidth(3);
  f3->SetTitle("30Ne");
  f4->SetLineColor(kCyan);
  f4->SetLineWidth(3);
  f4->SetTitle("30Na_30Ne");
  f5->SetLineColor(kOrange);
  f5->SetLineWidth(3);
  f5->SetTitle("29Na_30Ne");
  f6->SetLineColor(kMagenta);
  f6->SetLineWidth(3);
  f6->SetTitle("31Na_31Ne");
  

  gr->GetListOfFunctions()->Add(f0);
  gr->GetListOfFunctions()->Add(f1);
  gr->GetListOfFunctions()->Add(f2);
  gr->GetListOfFunctions()->Add(f3);
  gr->GetListOfFunctions()->Add(f4);
  gr->GetListOfFunctions()->Add(f5);
  gr->GetListOfFunctions()->Add(f6);

  gr->GetYaxis()->SetRangeUser(0, Ymax*1.05);
  gr->SetTitle(Form("31Ne decay curve fit within %.1fms, bin in %.1fms", (binnum*rebin/10.), (rebin/10.)));

  TCanvas *c = new TCanvas;
  gr->Draw();

  auto legend = new TLegend(0.2,0.7,0.4,0.9);
  legend->SetNColumns(2);
  legend->AddEntry(f0, "flat bg", "l");
  legend->AddEntry(f1, "exp bg", "l");
  legend->AddEntry(f2, "31Ne", "l");
  legend->AddEntry(f3, "30Ne", "l");
  legend->AddEntry(f4, "30Na<-30Ne", "l");
  legend->AddEntry(f5, "29Na<-30Ne", "l");
  legend->AddEntry(f6, "31Na<-31Ne", "l");
  legend->Draw();


}


//============= Calculate with different R(A) and t1/2(31Ne) ==============//
//return map x:
//x.1st element is t1/2(30Ne) fixed in the fitting function
//x.2nd element is a vector:
//[0] = const bg;
//[1] = A(exp_bg);
//[2] = t1/2(exp_bg);
//[3] = A(31Ne);
//[4] = t1/2(31Ne);
//[5] = A(30Ne);
//[6] = t1/2(30Ne);
//[7] = t1/2(30Na);
//[8] = t1/2(29Na);
//[9] = br(30Ne_bn);
//[10]= t1/2(31Na);
//[11]= chi2;
//[12]= br(31ne_bn), calculated;
map<double, std::vector<double>> CalPar(TH1D *hist, int rebin=1, int binnum=-1, double chi2_min=2){  

  std::pair<std::vector<double>, std::vector<double>> tempp;
  map<double, std::vector<double>> p;
  for(int i=0;i<7;i++){
    double fixp = 7.0+i*0.1; //t1/2(30Ne), fixed
    tempp.first.clear();
    tempp.second.clear();
    tempp = searchinitPar(hist, rebin, binnum, chi2_min,fixp);
    p[fixp] = tempp.first;
  }
  
  int npar =tempp.first.size();  
  //printf("\n\n\n\n");
  for(int i=0;i<7;i++){
    double fixp = 7.0+i*0.1; //t1/2(30Ne), fixed
    double A1 = p[fixp][3];  //A(31Ne)
    double A0 = p[fixp][5];  //A(30Ne)
    double N1 = A1/(rebin/10.)/(0.693/p[fixp][4]);
    double N0 = A0/(rebin/10.)/(0.693/p[fixp][6]);
    double BR = (1-p[fixp][9])*A0*R/A1;
    p[fixp].push_back(BR);
    //printf("%.1f %f %f %f %f %f %f %f\n", fixp, p[fixp][npar-1], BR, A1, A0, p[fixp][0], p[fixp][1], p[fixp][2]);
  }

  return p;

}


//====================================================//
//Based on CalPar() to loop time window
void SaveDat(TH1D *hist, int rebin, double chi2_min=2){
 
  std::ofstream ofile;
  int Ratio = R*100;
  ofile.open(Form("/home/zhu/packages/BCSSort/CORAnalysis/31ne_hlfit/isotope_fitdat/3ms_fix/R%i.dat",Ratio));
  ofile <<"R(A)"      <<"\t"
        <<"t1/2(31Ne)"<<"\t"   
        <<"t1/2(30Ne)"<<"\t"
        <<"twindow"   <<"\t"
        <<"fit chi2"  <<"\t"
        <<"br(31Ne)"  <<"\t"
        <<"A(31Ne)"   <<"\t"
        <<"A(30Ne)"   <<"\t"
        <<"const bg"  <<"\t"
        <<"A(exp_bg)" <<"\t"
        <<"t1/2(bg)"  <<std::endl;


  int binnum[8];  // twindow = 30+i*10 = [30,100]ms;
  for(int i=0;i<8;i++){
    binnum[i] = (30+10*i)/rebin*10;
  }
 
  for(int i=0;i<8;i++){
    map<double, std::vector<double>> p = CalPar(hist,rebin, binnum[i], chi2_min);
    double twindow = binnum[i]/10*rebin;
    for(int j=0;j<7;j++){
      double fixp = 7.0+0.1*j;
      ofile << R           <<"\t"
            << p[fixp][4]  <<"\t"
            << p[fixp][6]  <<"\t"
            << twindow     <<"\t"
            << p[fixp][11] <<"\t"
            << p[fixp][12] <<"\t"
            << p[fixp][3]  <<"\t"
            << p[fixp][5]  <<"\t"
            << p[fixp][0]  <<"\t"
            << p[fixp][1]  <<"\t"
            << p[fixp][2]  <<std::endl;
    }
  } 

  ofile.close();



}










