

#include<cstdio>
#include<TGraph.h>
#include<TGraphErrors.h>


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
double MYFit(double *x, double *par) {
  //par[0]: A_33Na
  //par[1]: t1/2_33Na
  //par[2]: t1/2_33Mg
  //par[3]: t1/2_32Mg
  //par[4]: t1/2_31Mg
  //par[5]: t1/2_33Al
  //par[6]: t1/2_32Al
  //par[7]: t1/2_31Al
  //par[8]: br_(33Na_bn)
  //par[9]: br_(33Na_b2n)
  //par[10]: br_(33Mg_bn)
  //par[11]:br_(32Mg_bn)
  //par[12]:A_exp bg  
  //par[13]:t1/2_exp bg

  double par1[2]; //33Na
  double par2[3]; //33Mg
  double par3[3]; //32Mg
  double par4[3]; //31Mg
  double par5[4]; //33Al<-33Mg
  double par6[4]; //32Al<-32Mg
  double par7[4]; //32Al<-33Mg
  double par8[4]; //31Al<-32Mg
  double par9[4]; //31Al<-31Mg

  //33Na
  par1[0]=par[0];
  par1[1]=par[1];
  
  //33Mg<-33Na
  par2[0]=par[0];
  par2[1]=par[1];
  par2[2]=par[2];

  //32Mg<-33Na
  par3[0]=par[0];
  par3[1]=par[1];
  par3[2]=par[3];
 
  //31Mg<-33Na
  par4[0]=par[0];
  par4[1]=par[1];
  par4[2]=par[4];

  //33Al<-33Mg<-33Na
  par5[0]=par[0];
  par5[1]=par[1];
  par5[2]=par[2];
  par5[3]=par[5];

  //32Al<-32Mg<-33Na
  par6[0]=par[0];
  par6[1]=par[1];
  par6[2]=par[3];
  par6[3]=par[6];
  
  //32Al<-33Mg<-33Na
  par7[0]=par[0];
  par7[1]=par[1];
  par7[2]=par[2];
  par7[3]=par[6];
  
  //31Al<-32Mg<-33Na
  par8[0]=par[0];
  par8[1]=par[1];
  par8[2]=par[3];
  par8[3]=par[7];
  
  //31Al<-31Mg<-33Na
  par9[0]=par[0];
  par9[1]=par[1];
  par9[2]=par[4];
  par9[3]=par[7];
  
  double bg = par[12]*TMath::Exp(-0.693/par[13]*x[0]);
  
  double value = bg 
               + Bateman(x, par1,1)                       //33Na
               + (1-par[8]-par[9])*Bateman(x,par2,2)      //33Mg<-33Na
               + par[8]*Bateman(x,par3,2)                 //32Mg<-33Na
               + par[9]*Bateman(x,par4,2)                 //31Mg<-33Na
               + (1-par[10])*(1-par[8]-par[9])*Bateman(x,par5,3)//33Al<-33Mg<-33Na
               + (1-par[11])*par[8]*Bateman(x,par6,3)           //32Al<-32Mg<-33Na
               + par[10]*(1-par[8]-par[9])*Bateman(x,par7,3)    //32Al<-33Mg<-33Na
               + par[11]*par[8]*Bateman(x,par8,3)               //31Al<-32Mg<-33Na
               + par[9]*Bateman(x,par9,3);                      //31Al<-31Mg<-33Na
  
  return value;
}
//================================== Math model for fitting plot =================================//
//par[0] = 0 => bg plot;
//par[0] >=0 => the value of par[0] = isotope number (parent=1, daughter=2, granddaughter=3)
double Draw_fit(double *x, double *par){
  double sum = 0;

  //if(par[0]==0) sum = par[1]*(1 + par[2]*x[0] + par[3]*x[0]*x[0]);
  if(par[0]==0) sum = par[1]*(0+TMath::Exp(-0.693/par[2]*x[0]));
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
  //for(int i=1;i<=binnum;i++){ //i=2 to skip 1st bin
  for(int i=250;i<=binnum;i++){ //i=2 to skip 1st bin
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
std::pair<std::vector<double>, std::vector<double>> searchinitPar(TH1D *hist1, int rebin=1, int binnum=-1, double chi2_min=2.){
  
  int npar = 14;
  std::pair<std::vector<double>,std::vector<double>> presult;  
  
  TH1D *th1 = (TH1D *)hist1->Clone("th1");
  th1->Rebin(rebin);
  int nbins = th1->GetNbinsX();
  if(binnum<0) binnum = nbins;
  if(binnum>nbins) { printf("WARNING: Fitting range is beyond the histogram!!!\n"); }
  TGraph *gr = convert_th1_tgr(th1, binnum); 
  double Ymax = th1->GetMaximum();
  double Ymin = th1->GetMinimum();

  // Initila Pars Guess
  double p[npar];
  
  p[0] = 1000*rebin/10.;//A_33Na
  p[1] = 8.0;           //t1/2_33Na
  p[2] = 90;            //t1/2_33Mg
  p[3] = 86;            //t1/2_32Mg
  p[4] = 27;            //t1/2_31Mg
  p[5] = 40.5;          //t1/2_33Al
  p[6] = 33.0;          //t1/2_32Al
  p[7] = 664;           //t1/2_31Al
  p[8] = 0.47;          //br_(33Na_bn)
  p[9] = 0.13;          //br_(33Na_b2n)
  p[10] = 0.14;          //br_(33Mg_bn)
  p[11]= 0.055;         //br_(32Mg_bn)
  p[12]= 100*rebin/10.; //A_exp bg  
  p[13]= 500;           //t1/2_exp bg

  TF1 *fx = new TF1("fx",MYFit,0,binnum*rebin/10,npar);
  for(int i=0;i<npar;i++){
    fx->SetParameter(i,p[i]);
  }

  fx->SetParName(0, "A(33Na)");
  fx->SetParName(1, "t1/2(33Na)");
  fx->SetParName(2, "t1/2(33Mg)");
  fx->SetParName(3, "t1/2(32Mg)");
  fx->SetParName(4, "t1/2(31Mg)");
  fx->SetParName(5, "t1/2(33Al)");
  fx->SetParName(6, "t1/2(32Al)");
  fx->SetParName(7, "t1/2(31Al)");
  fx->SetParName(8, "br(33Na_bn)");
  fx->SetParName(9, "br(33Na_b2n)");
  fx->SetParName(10,"br(33Mg_bn)");
  fx->SetParName(11,"br(32Mg_bn)");
  fx->SetParName(12, "A(exp_bg)");
  fx->SetParName(13,"t1/2(exp_bg)");

  fx->SetParLimits(0,0,Ymax);                                                 
  fx->SetParLimits(1,6,9);        
  fx->SetParLimits(12,0,Ymax);         
  fx->SetParLimits(13,700,1e8);         

  fx->SetParLimits(8,0,0.53);         
  fx->SetParLimits(9,0,0.17);         
 
  //fx->FixParameter(0,1838);
  fx->FixParameter(1,7.9);
  fx->FixParameter(2,90.5);
  fx->FixParameter(3,86.);
  fx->FixParameter(4,270);
  fx->FixParameter(5,41.7);
  fx->FixParameter(6,33.);
  fx->FixParameter(7,644);
  //fx->FixParameter(8,0.47);
  //fx->FixParameter(9,0.13);
  fx->FixParameter(10,0.14);
  fx->FixParameter(11,0.055);

  gr->Fit(fx); 
  double chi2 = fx->GetChisquare();
  double ndf = fx->GetNDF();
  for(int i=0;i<npar;i++){
    presult.first.push_back(fx->GetParameter(i));
  }

  // change parmeter guess linealy(You can change math formular and conditions to stop)
  int iteration=0;
  while(chi2>1){
    
    for(int ipar=0;ipar<npar;ipar++){
      fx->SetParameter(ipar,presult.first[ipar]);
    }
    

    gr->Fit(fx);

    double test_chi2 = fx->GetChisquare();
    test_chi2 = test_chi2/ndf;
    // if chi2<min_chi2 && chi2 start increasing OR the current chi2<1 OR iteration over 100times,
    // stop searching initial parameters and return;
    if((test_chi2 > chi2 && test_chi2<chi2_min) || (test_chi2<0.7) || iteration>100){
      if(fabs(chi2-1)>fabs(test_chi2-1) && chi2>2){
        printf("chi2 = %f\n", test_chi2);
        presult.first.clear();
        presult.second.clear();
        for(int i=0;i<npar;i++){
          presult.first.push_back(fx->GetParameter(i));
          presult.second.push_back(fx->GetParError(i));
          printf("p[%i] = %f\n", i,presult.first[i]);
        }
      }else{
        printf("chi2 = %f\n", chi2);
        for(int i=0;i<npar;i++){
          printf("p[%i] = %f\n", i,presult.first[i]);
        }
      }
      break;
    }
    if(test_chi2<chi2){
      presult.first.clear();
      presult.second.clear();
      for(int i=0;i<npar;i++){
        presult.first.push_back(fx->GetParameter(i));
        presult.second.push_back(fx->GetParError(i));
      }
      presult.first.push_back(test_chi2);
    }
    chi2 = test_chi2;
    iteration++;
  }

  return presult;

}

//============================= Draw fitting results ============================//

void FitHL(TH1D *hist1, int rebin=1, int binnum=-1, double chi2_min=2){
  
  //gStyle->SetOptStat(0);
  //gStyle->SetOptFit(0);

  std::pair<std::vector<double>, std::vector<double>> p = searchinitPar(hist1, rebin, binnum, chi2_min);
  int npar = p.first.size()-1;
  TH1D *th1 = (TH1D *)hist1->Clone("th1");
  th1->Rebin(rebin);
  double Ymax = th1->GetMaximum();
  double Ymin = th1->GetMinimum();
  int nbins = th1->GetNbinsX();
  if(binnum<0) binnum = nbins;
  if(binnum>nbins) { printf("WARNING: Fitting range is beyond the histogram!!!\n"); }

  TGraph *gr = convert_th1_tgr(th1, binnum); 
  TF1 *fx = new TF1("fx",MYFit,0,binnum*rebin/10,npar);
  for(int i=0;i<npar;i++){
    fx->SetParameter(i,p.first[i]);
  }
  fx->SetLineColor(kRed);
  fx->SetLineWidth(2);
  gr->GetListOfFunctions()->Add(fx);
  
  //TF1 *f0 = new TF1("f0","[0]",0,binnum*rebin/10);       // constant bg
  //f0->SetParameter(0,p.first[6]);

  TF1 *f1 = new TF1("f1",Draw_fit,0,binnum*rebin/10,3);  // total bg
  f1->SetParameter(0,0);                                 // return parent curve
  f1->SetParameter(1,p.first[12]);                        // A_exp_bg
  f1->SetParameter(2,p.first[13]);                        // t1/2_exp_bg

  TF1 *f2 = new TF1("f2",Draw_fit,0,binnum*rebin/10,5);  // 33Na
  f2->SetParameter(0,1);                                 // return parent curve
  f2->SetParameter(1,p.first[12]);                        // constant bg
  f2->SetParameter(2,1);                                 // braching ratio
  f2->SetParameter(3,p.first[0]);                        // actvity
  f2->SetParameter(4,p.first[1]);                        // parent t1/2

  TF1 *f3 = new TF1("f3",Draw_fit,0,binnum*rebin/10,6);  // 33Mg
  f3->SetParameter(0,2);                                 // model choose 
  f3->SetParameter(1,p.first[12]);                        // constant bg
  f3->SetParameter(2,(1-p.first[8]-p.first[9]));         // branching ratio
  f3->SetParameter(3,p.first[0]);                        // acitivity
  f3->SetParameter(4,p.first[1]);                        // parent(33Na) t1/2
  f3->SetParameter(5,p.first[2]);                        // daughter(33Mg) t1/2

  TF1 *f4 = new TF1("f4",Draw_fit,0,binnum*rebin/10,6);  // 32Mg
  f4->SetParameter(0,2);                                 // return grand curve
  f4->SetParameter(1,p.first[12]);                        // constant bg
  f4->SetParameter(2,p.first[8]);                        // braching ratio
  f4->SetParameter(3,p.first[0]);                        // activity
  f4->SetParameter(4,p.first[1]);                        // parent(33Na) t1/2
  f4->SetParameter(5,p.first[3]);                        // daughter(32Mg) t1/2

  TF1 *f5 = new TF1("f5",Draw_fit,0,binnum*rebin/10,6);  // 31Mg
  f5->SetParameter(0,2);                                 // return grand curve
  f5->SetParameter(1,p.first[12]);                        // constant bg
  f5->SetParameter(2,p.first[9]);                        // braching ratio
  f5->SetParameter(3,p.first[0]);                        // activity
  f5->SetParameter(4,p.first[1]);                        // parent(33Na) t1/2
  f5->SetParameter(5,p.first[4]);                        // daughter(31Mg) t1/2

  TF1 *f6 = new TF1("f6",Draw_fit,0,binnum*rebin/10,7);  // 33Al<-33Mg
  f6->SetParameter(0,3);                                 // return daughter curve
  f6->SetParameter(1,p.first[12]);                        // constant bg
  f6->SetParameter(2,(1-p.first[10])*(1-p.first[8]-p.first[9]));         // branching ratio
  f6->SetParameter(3,p.first[0]);                        // activity
  f6->SetParameter(4,p.first[1]);                        // parent(33Na) t1/2
  f6->SetParameter(5,p.first[2]);                        // daughter(33Mg) 1/2
  f6->SetParameter(6,p.first[5]);                        // grand(33Al) t1/2

  TF1 *f7 = new TF1("f7",Draw_fit,0,binnum*rebin/10,7);  // 32Al<-32Mg
  f7->SetParameter(0,3);                                 // return daughter curve
  f7->SetParameter(1,p.first[12]);                        // constant bg
  f7->SetParameter(2,(1-p.first[11])*p.first[8]);                        // branching ratio
  f7->SetParameter(3,p.first[0]);                        // activity
  f7->SetParameter(4,p.first[1]);                        // parent(33Na) t1/2
  f7->SetParameter(5,p.first[3]);                        // daughter(32Mg) 1/2
  f7->SetParameter(6,p.first[6]);                        // grand(32Al) t1/2

  TF1 *f8 = new TF1("f8",Draw_fit,0,binnum*rebin/10,7);  // 32Al<-33Mg
  f8->SetParameter(0,3);                                 // return daughter curve
  f8->SetParameter(1,p.first[12]);                        // constant bg
  f8->SetParameter(2,p.first[10]*(1-p.first[8]-p.first[9]));         // branching ratio
  f8->SetParameter(3,p.first[0]);                        // activity
  f8->SetParameter(4,p.first[1]);                        // parent(33Na) t1/2
  f8->SetParameter(5,p.first[2]);                        // daughter(33Mg) 1/2
  f8->SetParameter(6,p.first[6]);                        // grand(32Al) t1/2

  TF1 *f9 = new TF1("f9",Draw_fit,0,binnum*rebin/10,7);  // 31Al<-32Mg
  f9->SetParameter(0,3);                                 // return daughter curve
  f9->SetParameter(1,p.first[12]);                        // constant bg
  f9->SetParameter(2,p.first[11]*p.first[8]);            // branching ratio
  f9->SetParameter(3,p.first[0]);                        // activity
  f9->SetParameter(4,p.first[1]);                        // parent(33Na) t1/2
  f9->SetParameter(5,p.first[3]);                        // daughter(32Mg) 1/2
  f9->SetParameter(6,p.first[7]);                        // grand(31Al) t1/2

  TF1 *f10 = new TF1("f10",Draw_fit,0,binnum*rebin/10,7);  // 31Al<-31Mg
  f10->SetParameter(0,3);                                 // return daughter curve
  f10->SetParameter(1,p.first[12]);                       // constant bg
  f10->SetParameter(2,p.first[9]);                        // branching ratio
  f10->SetParameter(3,p.first[0]);                        // activity
  f10->SetParameter(4,p.first[1]);                        // parent(33Na) t1/2
  f10->SetParameter(5,p.first[4]);                        // daughter(31Mg) 1/2
  f10->SetParameter(6,p.first[7]);                        // grand(31Al) t1/2



  //f0->SetLineWidth(4);
  //f0->SetTitle("flat bg");
  f1->SetLineColor(kBlue);
  f1->SetLineWidth(4);
  f1->SetTitle("bg");
  f2->SetLineColor(kGreen);
  f2->SetLineWidth(4);
  f2->SetTitle("33Na");
  f3->SetLineColor(kViolet);
  f3->SetLineWidth(4);
  f3->SetTitle("33Mg");
  f4->SetLineColor(kCyan);
  f4->SetLineWidth(4);
  f4->SetTitle("32Mg");
  f5->SetLineColor(kBlack);
  f5->SetLineWidth(4);
  f5->SetTitle("31Mg");
  f6->SetLineColor(kOrange);
  f6->SetLineWidth(4);
  f6->SetTitle("33Al");
  f7->SetLineColor(kRed+3);
  f7->SetLineWidth(4);
  f7->SetTitle("32Al<-32Mg");
  f8->SetLineColor(kGreen+3);
  f8->SetLineWidth(4);
  f8->SetTitle("32Al<-33Mg");
  f9->SetLineColor(kCyan+3);
  f9->SetLineWidth(4);
  f9->SetTitle("31Al<-32Mg");
  f10->SetLineColor(kViolet+3);
  f10->SetLineWidth(4);
  f10->SetTitle("31Al<-31Mg");

  
  //gStyle->SetOptStat(0);
  //gStyle->SetOptFit(0);

  double nbg = p.first[12];
  cout << "N(33Na) = " << f2->Integral(0,50) - f1->Integral(0,50)<<endl;
  cout << "N(32Mg) = " << f4->Integral(0,50) - f1->Integral(0,50)<<endl;

  //gr->GetListOfFunctions()->Add(f0);
  gr->GetListOfFunctions()->Add(f1);
  gr->GetListOfFunctions()->Add(f2);
  gr->GetListOfFunctions()->Add(f3);
  gr->GetListOfFunctions()->Add(f4);
  gr->GetListOfFunctions()->Add(f5);
  gr->GetListOfFunctions()->Add(f6);
  gr->GetListOfFunctions()->Add(f7);
  gr->GetListOfFunctions()->Add(f8);
  gr->GetListOfFunctions()->Add(f9);
  gr->GetListOfFunctions()->Add(f10);

  gr->GetYaxis()->SetRangeUser(Ymin*0.95, Ymax*1.05);

  TCanvas *c = new TCanvas;
  gr->Draw();
  
  auto legend = new TLegend(0.2,0.7,0.4,0.9);
  legend->SetNColumns(2);
  //legend->AddEntry(f0, "flat bg", "l");
  legend->AddEntry(f1, "exp bg", "l");
  legend->AddEntry(f2, "33Na", "l");
  legend->AddEntry(f3, "33Mg", "l");
  legend->AddEntry(f4, "32Mg", "l");
  legend->AddEntry(f5, "31Mg", "l");
  legend->AddEntry(f6, "33Al", "l");
  legend->AddEntry(f7, "32Al<-32Mg", "l");
  legend->AddEntry(f8, "32Al<-33Mg", "l");
  legend->AddEntry(f9, "31Al<-32Mg", "l");
  legend->AddEntry(f10,"31Al<-31Mg", "l");
  legend->Draw();


}

//============================= Convert to TXT ============================//

void Convert(TH1D *hist1, int rebin=1, int binnum=-1, double chi2_min=2){

  std::pair<std::vector<double>, std::vector<double>> p = searchinitPar(hist1, rebin, binnum, chi2_min);
  int npar = p.first.size()-1;
  TH1D *th1 = (TH1D *)hist1->Clone("th1");
  th1->Rebin(rebin);
  double Ymax = th1->GetMaximum();
  double Ymin = th1->GetMinimum();
  int nbins = th1->GetNbinsX();
  if(binnum<0) binnum = nbins;
  if(binnum>nbins) { printf("WARNING: Fitting range is beyond the histogram!!!\n"); }

  TGraph *gr = convert_th1_tgr(th1, binnum); 
  TF1 *fx = new TF1("fx",MYFit,0,binnum*rebin/10,npar);
  for(int i=0;i<npar;i++){
    fx->SetParameter(i,p.first[i]);
  }
  fx->SetLineColor(kRed);
  fx->SetLineWidth(2);
  gr->GetListOfFunctions()->Add(fx);
  
  TF1 *f0 = new TF1("f0","[0]",0,binnum*rebin/10);       // constant bg
  f0->SetParameter(0,p.first[11]);

  TF1 *f1 = new TF1("f1",Draw_fit,0,binnum*rebin/10,3);  // total bg
  f1->SetParameter(0,0);                                 // return parent curve
  f1->SetParameter(1,p.first[11]);                        // A_exp_bg
  f1->SetParameter(2,p.first[12]);                        // t1/2_exp_bg

  TF1 *f2 = new TF1("f2",Draw_fit,0,binnum*rebin/10,5);  // 33Na
  f2->SetParameter(0,1);                                 // return parent curve
  f2->SetParameter(1,p.first[11]);                        // constant bg
  f2->SetParameter(2,1);                                 // braching ratio
  f2->SetParameter(3,p.first[0]);                        // actvity
  f2->SetParameter(4,p.first[1]);                        // parent t1/2

  TF1 *f3 = new TF1("f3",Draw_fit,0,binnum*rebin/10,6);  // 33Mg
  f3->SetParameter(0,2);                                 // model choose 
  f3->SetParameter(1,p.first[11]);                        // constant bg
  f3->SetParameter(2,(1-p.first[7]-p.first[8]));         // branching ratio
  f3->SetParameter(3,p.first[0]);                        // acitivity
  f3->SetParameter(4,p.first[1]);                        // parent(33Na) t1/2
  f3->SetParameter(5,p.first[2]);                        // daughter(33Mg) t1/2

  TF1 *f4 = new TF1("f4",Draw_fit,0,binnum*rebin/10,6);  // 32Mg
  f4->SetParameter(0,2);                                 // return grand curve
  f4->SetParameter(1,p.first[11]);                        // constant bg
  f4->SetParameter(2,p.first[7]);                        // braching ratio
  f4->SetParameter(3,p.first[0]);                        // activity
  f4->SetParameter(4,p.first[1]);                        // parent(33Na) t1/2
  f4->SetParameter(5,p.first[3]);                        // daughter(32Mg) t1/2

  TF1 *f5 = new TF1("f5",Draw_fit,0,binnum*rebin/10,6);  // 31Mg
  f5->SetParameter(0,2);                                 // return grand curve
  f5->SetParameter(1,p.first[11]);                        // constant bg
  f5->SetParameter(2,p.first[8]);                        // braching ratio
  f5->SetParameter(3,p.first[0]);                        // activity
  f5->SetParameter(4,p.first[1]);                        // parent(33Na) t1/2
  f5->SetParameter(5,p.first[4]);                        // daughter(31Mg) t1/2

  TF1 *f6 = new TF1("f6",Draw_fit,0,binnum*rebin/10,7);  // 33Al
  f6->SetParameter(0,3);                                 // return daughter curve
  f6->SetParameter(1,p.first[11]);                        // constant bg
  f6->SetParameter(2,(1-p.first[9])*(1-p.first[7]-p.first[8]));         // branching ratio
  f6->SetParameter(3,p.first[0]);                        // activity
  f6->SetParameter(4,p.first[1]);                        // parent(33Na) t1/2
  f6->SetParameter(5,p.first[2]);                        // daughter(33Mg) 1/2
  f6->SetParameter(6,p.first[5]);                        // grand(33Al) t1/2

  TF1 *f7 = new TF1("f7",Draw_fit,0,binnum*rebin/10,7);  // 32Al<-32Mg
  f7->SetParameter(0,3);                                 // return daughter curve
  f7->SetParameter(1,p.first[11]);                        // constant bg
  f7->SetParameter(2,(1-p.first[10])*p.first[7]);                        // branching ratio
  f7->SetParameter(3,p.first[0]);                        // activity
  f7->SetParameter(4,p.first[1]);                        // parent(33Na) t1/2
  f7->SetParameter(5,p.first[3]);                        // daughter(32Mg) 1/2
  f7->SetParameter(6,p.first[6]);                        // grand(32Al) t1/2

  TF1 *f8 = new TF1("f8",Draw_fit,0,binnum*rebin/10,7);  // 33Al<-33Mg
  f8->SetParameter(0,3);                                 // return daughter curve
  f8->SetParameter(1,p.first[11]);                        // constant bg
  f8->SetParameter(2,p.first[9]*(1-p.first[7]-p.first[8]));         // branching ratio
  f8->SetParameter(3,p.first[0]);                        // activity
  f8->SetParameter(4,p.first[1]);                        // parent(33Na) t1/2
  f8->SetParameter(5,p.first[2]);                        // daughter(33Mg) 1/2
  f8->SetParameter(6,p.first[6]);                        // grand(32Al) t1/2
  
  f1->SetLineColor(kBlue);
  f1->SetLineWidth(4);
  f1->SetTitle("bg");
  f2->SetLineColor(kGreen);
  f2->SetLineWidth(4);
  f2->SetTitle("33Na");
  f3->SetLineColor(kViolet);
  f3->SetLineWidth(4);
  f3->SetTitle("33Mg");
  f4->SetLineColor(kCyan);
  f4->SetLineWidth(4);
  f4->SetTitle("32Mg");
  f5->SetLineColor(kBlack);
  f5->SetLineWidth(4);
  f5->SetTitle("31Mg");
  f6->SetLineColor(kOrange);
  f6->SetLineWidth(4);
  f6->SetTitle("33Al");
  f7->SetLineColor(kRed+3);
  f7->SetLineWidth(4);
  f7->SetTitle("32Al<-32Mg");
  f8->SetLineColor(kGreen+3);
  f8->SetLineWidth(4);
  f8->SetTitle("32Al<-33Mg");

  //gStyle->SetOptStat(0);
  //gStyle->SetOptFit(0);

  double nbg = p.first[11];
  cout << "N(33Na) = " << f2->Integral(0,50) - f1->Integral(0,50)<<endl;
  cout << "N(32Mg) = " << f4->Integral(0,50) - f1->Integral(0,50)<<endl;

  //gr->GetListOfFunctions()->Add(f0);
  gr->GetListOfFunctions()->Add(f1);
  gr->GetListOfFunctions()->Add(f2);
  gr->GetListOfFunctions()->Add(f3);
  gr->GetListOfFunctions()->Add(f4);
  gr->GetListOfFunctions()->Add(f5);
  gr->GetListOfFunctions()->Add(f6);
  gr->GetListOfFunctions()->Add(f7);
  gr->GetListOfFunctions()->Add(f8);

  gr->GetYaxis()->SetRangeUser(Ymin*0.95, Ymax*1.05);

  TCanvas *c = new TCanvas;
  gr->Draw();
  
  auto legend = new TLegend(0.2,0.7,0.4,0.9);
  legend->SetNColumns(2);
  //legend->AddEntry(f0, "flat bg", "l");
  legend->AddEntry(f1, "exp bg", "l");
  legend->AddEntry(f2, "33Na", "l");
  legend->AddEntry(f3, "33Mg", "l");
  legend->AddEntry(f4, "32Mg", "l");
  legend->AddEntry(f5, "31Mg", "l");
  legend->AddEntry(f6, "33Al", "l");
  legend->AddEntry(f7, "32Al<-32Mg", "l");
  legend->AddEntry(f8, "32Al<-33Mg", "l");
  legend->Draw();
  
  //====================== convert TF1 to txt file ========================//
  std::ofstream ofile1;
  ofile1.open("decaycurve.dat");

  std::vector<double> myx;
  std::vector<double> myy;
  std::vector<double> mydx;
  std::vector<double> mydy;
  for(int i=2;i<=binnum;i++){
    myx.push_back(th1->GetBinCenter(i));
    myy.push_back(th1->GetBinContent(i));
    mydx.push_back(0);                    // X-error
    mydy.push_back(sqrt(myy.back()));     // Y-error
    ofile1<<myx.back()<<"\t"
      <<myy.back()<<"\t"
      <<mydx.back()<<"\t"
      <<mydy.back()<<std::endl;
  }

  std::ofstream ofile2;
  ofile2.open("fit.dat");
  std::ofstream ofile3;
  ofile3.open("flat_bg.dat");
  std::ofstream ofile4;
  ofile4.open("fit33Na.dat");
  std::ofstream ofile5;
  ofile5.open("fit33Mg.dat");
  std::ofstream ofile6;
  ofile6.open("fit32Mg.dat");
  std::ofstream ofile7;
  ofile7.open("fit31Mg.dat");
  std::ofstream ofile8;
  ofile8.open("fit33Al.dat");
  std::ofstream ofile9;
  ofile9.open("fit32Al_32Mg.dat");
  std::ofstream ofile10;
  ofile10.open("fit32Al_33Mg.dat");


  for(double i=0;i<binnum*rebin/10.;i++){
    ofile2 << i << "\t" << fx->Eval(i) << std::endl;
    ofile3 << i << "\t" << f0->Eval(i) << std::endl;
    ofile4 << i << "\t" << f2->Eval(i) << std::endl;
    ofile5 << i << "\t" << f3->Eval(i) << std::endl;
    ofile6 << i << "\t" << f4->Eval(i) << std::endl;
    ofile7 << i << "\t" << f5->Eval(i) << std::endl;
    ofile8 << i << "\t" << f6->Eval(i) << std::endl;
    ofile9 << i << "\t" << f7->Eval(i) << std::endl;
    ofile10<< i << "\t" << f8->Eval(i) << std::endl;
  }


}




void hlerrcheck(TH1D *hist, int rebin, double chi2_min=-1){
 
  
  int size = 10;
  int binnum;
  if(chi2_min<0) chi2_min=2;
  TGraph *tempgr[size];
  std::pair<std::vector<double>, std::vector<double>> p[size];
  TH1D *th1[size]; 
  TF1 *fx[size];
  TF1 *f0[size];
  TF1 *f1[size];
  TF1 *f2[size];
  TF1 *f3[size];
  TF1 *f4[size];
  TF1 *f5[size];
  TLegend *legend[size];
   
  TCanvas *c = new TCanvas;
  c->SetTitle(Form("bin in %.1fms",rebin/10.));
  c->Divide(3,3);

  gStyle->SetOptStat(0);
  gStyle->SetOptFit(0);
  
  for(int i=0;i<size;i++){
    binnum = (1000+500*i)/rebin;
    fx[i] = new TF1(Form("fx%i",i),MYFit,0,binnum*rebin/10,9);
    fx[i]->SetLineColor(kRed);
    fx[i]->SetLineWidth(3);
    p[i].first.clear();
    p[i].second.clear();
    th1[i] = (TH1D *)hist->Clone(Form("decaytime_%ims_rebin_%i",binnum/10,rebin));
    th1[i]->Rebin(rebin);
    double Ymax = th1[i]->GetMaximum();
    double Ymin = th1[i]->GetMinimum();
    tempgr[i] = convert_th1_tgr(th1[i], binnum);
    tempgr[i]->SetTitle(Form("decaytime = %ims, bin in %.1fms",binnum*rebin/10,rebin/10.));
    p[i] = searchinitPar(hist,rebin,binnum,chi2_min);
    for(int npar=0;npar<p[i].second.size();npar++){
      fx[i]->SetParameter(npar,p[i].first[npar]);
    } 
    tempgr[i]->GetListOfFunctions()->Add(fx[i]);
    f0[i] = new TF1(Form("f0_%i",i),"[0]",0,binnum*rebin/10);       // constant bg
    f0[0]->SetParameter(0,p[i].first[7]);

    f1[i] = new TF1(Form("f1_%i",i),Draw_fit,0,binnum*rebin/10,4);  // total bg
    f1[i]->SetParameter(0,0);                                       // return bg
    f1[i]->SetParameter(1,p[i].first[7]);                           // offset
    f1[i]->SetParameter(2,p[i].first[8]);                           // slope
    f1[i]->SetParameter(3,p[i].first[9]);                           // quad

    f2[i] = new TF1(Form("f2_%i",i),Draw_fit,0,binnum*rebin/10,5);  // 30Ne
    f2[i]->SetParameter(0,1);                                       // return parent curve
    f2[i]->SetParameter(1,p[i].first[7]);                           // constant bg
    f2[i]->SetParameter(2,1);                                       // branching ratio
    f2[i]->SetParameter(3,p[i].first[0]);                           // actvity
    f2[i]->SetParameter(4,p[i].first[1]);                           // parent t1/2

    f3[i] = new TF1(Form("f3_%i",i),Draw_fit,0,binnum*rebin/10,6);  // 30Na
    f3[i]->SetParameter(0,2);                                       // model choose 
    f3[i]->SetParameter(1,p[i].first[7]);                           // constant bg
    f3[i]->SetParameter(2,1-p[i].first[5]);                         // branching ratio
    f3[i]->SetParameter(3,p[i].first[0]);                           // acitivity
    f3[i]->SetParameter(4,p[i].first[1]);                           // parent(30Ne) t1/2
    f3[i]->SetParameter(5,p[i].first[2]);                           // daughter(30Na) t1/2

    f4[i] = new TF1(Form("f4_%i",i),Draw_fit,0,binnum*rebin/10,6);  // 29Na
    f4[i]->SetParameter(0,2);                                       // return grand curve
    f4[i]->SetParameter(1,p[i].first[7]);                           // constant bg
    f4[i]->SetParameter(2,p[i].first[5]);                           // braching ratio
    f4[i]->SetParameter(3,p[i].first[0]);                           // activity
    f4[i]->SetParameter(4,p[i].first[1]);                           // parent(30Ne) t1/2
    f4[i]->SetParameter(5,p[i].first[3]);                           // daughter(29Na) t1/2

    f5[i] = new TF1(Form("f5_%i",i),Draw_fit,0,binnum*rebin/10,7);  // 30Mg
    f5[i]->SetParameter(0,3);                                       // return daughter curve
    f5[i]->SetParameter(1,p[i].first[7]);                           // constant bg
    f5[i]->SetParameter(2,(1-p[i].first[5])*(1-p[i].first[6]));     // branching ratio
    f5[i]->SetParameter(3,p[i].first[0]);                           // activity
    f5[i]->SetParameter(4,p[i].first[1]);                           // parent(30Ne) t1/2
    f5[i]->SetParameter(5,p[i].first[2]);                           // daughter(30Na) 1/2
    f5[i]->SetParameter(6,p[i].first[4]);                           // grand(30Mg) t1/2

    f0[i]->SetLineWidth(3);
    f0[i]->SetTitle("flat bg");
    f1[i]->SetLineColor(kBlue);
    f1[i]->SetLineWidth(3);
    f1[i]->SetTitle("exp bg");
    f2[i]->SetLineColor(kGreen);
    f2[i]->SetLineWidth(3);
    f2[i]->SetTitle("30Ne");
    f3[i]->SetLineColor(kViolet);
    f3[i]->SetLineWidth(3);
    f3[i]->SetTitle("30Na");
    f4[i]->SetLineColor(kCyan);
    f4[i]->SetLineWidth(3);
    f4[i]->SetTitle("29Na");
    f5[i]->SetLineColor(kBlack);
    f5[i]->SetLineWidth(3);
    f5[i]->SetTitle("30Mg");

    //tempgr[i]->GetListOfFunctions()->Add(f0[i]);
    tempgr[i]->GetListOfFunctions()->Add(f1[i]);
    tempgr[i]->GetListOfFunctions()->Add(f2[i]);
    tempgr[i]->GetListOfFunctions()->Add(f3[i]);
    tempgr[i]->GetListOfFunctions()->Add(f4[i]);
    tempgr[i]->GetListOfFunctions()->Add(f5[i]);

    //tempgr[i]->GetYaxis()->SetRangeUser(p[i].first[7]*0.9, Ymax*1.003);
    

    c->cd(i+1);
    tempgr[i]->Draw();
 
    legend[i] = new TLegend(0.7,0.7,0.9,0.9);
    //legend[i]->AddEntry(f0[i], "flat bg", "l");
    legend[i]->AddEntry(f1[i], "exp bg", "l");
    legend[i]->AddEntry(f2[i], "30Ne", "l");
    legend[i]->AddEntry(f3[i], "30Na", "l");
    legend[i]->AddEntry(f4[i], "29Na", "l");
    legend[i]->AddEntry(f5[i], "30Mg", "l");
    legend[i]->Draw();
 
    double y = gPad->GetUymax();
     TText ptext[11];
     for(int j=0;j<p[i].first.size();j++){
       ptext[j].SetNDC();
       ptext[j].SetTextFont(1);
       ptext[j].SetTextColor(1);
       ptext[j].SetTextSize(0.03);
       if(j<p[i].first.size()-1){
         ptext[j].DrawText(0.3, y*(0.9-0.035*j), Form("p[%i] = %f(%f)",j,p[i].first[j],p[i].second[j]));
       }else{
         ptext[j].DrawText(0.3, y*(0.9-0.035*j), Form("chi2 = %f",p[i].first[j]));
       }
     }
 

    c->Update();

  }

}


