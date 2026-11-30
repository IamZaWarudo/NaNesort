

#include<cstdio>
#include<TGraph.h>
#include<TGraphErrors.h>

double R = 0.28; //ratio of activity 30Na(31Ne/30Ne) 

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

  //par[0]: A_(exp_bg);   = ?
  //par[1]: t1/2(exp_bg); = ?
  //par[2]: A_(30Ne);     = ?
  //par[3]: t1/2_(30Ne);  = 7.3
  //par[4]: t1/2_(30Na);  = 48
  //par[5]: t1/2_(29Na);  = 44.1
  //par[6]: br_(30Ne_bn); = 0.126 
  //par[7]: t1/2_(28Na);  = 30.5
  //par[8]: br_(30Ne_b2n);= 0.089
  //par[9]: t1/2_(30Mg);  = 317
  //par[10]:br_(30Na_bn); = 0.3
  
  //par[11]: A_(31Ne);    = ? 
  //par[12]:t1/2_(31Na);  = 3
  //par[13]:t1/2_(31Na);  = 17.4
  //par[14]:br_(31Ne_bn); = ?
  //par[15]:t1/2_(31Mg);  = 236
  //par[16]:br_(31Na_bn); = 0.37
 

  double bg = par[0]*TMath::Exp(-0.693/par[1]*x[0]);
  double par1[2];   //30Ne
  double par2[3];   //30Na(<-30Ne)
  double par3[3];   //29Na(<-30Ne)
  double par4[3];   //28Na(<-30Ne)
  double par5[4];   //30Mg(<-30Na<-30Ne)
  
  double par6[2];   //31Ne
  double par7[3];   //31Na(<-31Ne)
  double par8[3];   //30Na(<-31Ne)
  double par9[4];   //31Mg(<-31Na<-31Ne)
  double par10[4];  //30Mg(<-31Na<-31Ne)
  double par11[4];  //30Mg(<-30Na<-31Ne)

  // 30Ne
  par1[0] = par[2]; //A_(30Ne)
  par1[1] = par[3]; //t1/2_(30Ne)

  // 30Na<-30Ne
  par2[0] = par[2]; //A_(30Ne)
  par2[1] = par[3]; //t1/2_(30Ne)
  par2[2] = par[4]; //t1/2_(30Na)

  // 29Na<-30Ne
  par3[0] = par[2]; //A_(30Ne)
  par3[1] = par[3]; //t1/2_(30Ne)
  par3[2] = par[5]; //t1/2_(29Na)

  // 28Na<-30Ne
  par4[0] = par[2]; //A_(30Ne)
  par4[1] = par[3]; //t1/2_(30Ne)
  par4[2] = par[7]; //t1/2_(28Na)

  // 30Mg<-30Na<-30Ne
  par5[0] = par[2]; //A_(30Ne)
  par5[1] = par[3]; //t1/2_(30Ne)
  par5[2] = par[4]; //t1/2_(30Na)
  par5[3] = par[9]; //t1/2_(30Mg)

  // 31Ne
  par6[0] = par[11]; //A_(31Ne)
  par6[1] = par[12]; //t1/2_(31Ne)

  // 31Na<-31Ne
  par7[0] = par[11]; //A_(31Ne)
  par7[1] = par[12]; //t1/2_(31Ne)
  par7[2] = par[13]; //t1/2_(31Na)

  // 30Na<-31Ne
  par8[0] = par[11]; //A_(31Ne)
  par8[1] = par[12]; //t1/2_(31Ne)
  par8[2] = par[4];  //t1/2_(30Na)

  // 31Mg<-31Na<-31Ne
  par9[0] = par[11]; //A_(31Ne)
  par9[1] = par[12]; //t1/2_(31Ne)
  par9[2] = par[13]; //t1/2_(31Na)
  par9[3] = par[15]; //t1/2_(31Mg)

  // 30Mg<-31Na<-31Ne
  par10[0] = par[11];//A_(31Ne)
  par10[1] = par[12];//t1/2_(31Ne)
  par10[2] = par[13];//t1/2_(31Na)
  par10[3] = par[9]; //t1/2_(30Mg)

  // 30Mg<-30Na<-31Ne
  par11[0] = par[11];//A_(31Ne)
  par11[1] = par[12];//t1/2_(31Ne)
  par11[2] = par[4]; //t1/2_(30Na)
  par11[3] = par[9]; //t1/2_(30Mg)

  double value = bg
               + Bateman(x,par1,1)                                  //30Ne
               + (1-par[6]-par[8])*Bateman(x,par2,2)                //30Na<-30Ne
               + par[6]*Bateman(x,par3,2)                           //29Na<-30Ne
               + par[8]*Bateman(x,par4,2)                           //28Na<-30Ne
               + (1-par[10])*(1-par[6]-par[8])*Bateman(x,par5,3)    //30Mg<-30Na<-30Ne
               + Bateman(x,par6,1)                                  //31Ne
               + (1-par[14])*Bateman(x,par7,2)                      //31Na<-31Ne
               + par[14]*Bateman(x,par8,2)                          //30Na<-31Ne
               + 1*(1-par[14])*Bateman(x,par9,3)                    //31Mg<-31Na<-31Ne
               + (1-par[16])*(1-par[14])*Bateman(x,par10,3)         //30Mg<-31Na<-31Ne
               + (1-par[10])*par[14]*Bateman(x,par11,3);            //30Mg<-30Na<-31Ne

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
std::pair<std::vector<double>, std::vector<double>> searchinitPar(TH1D *hist, int rebin=1, int binnum=-1, double chi2_min=2.){

  std::pair<std::vector<double>,std::vector<double>> presult;

  TH1D *th1 = (TH1D *)hist->Clone("th1");
  th1->Rebin(rebin);
  int nbins = th1->GetNbinsX();
  if(binnum<0) binnum = nbins;
  TGraph *gr = convert_th1_tgr(th1, binnum);
  double Ymax = th1->GetMaximum();
  double Ymin = th1->GetMinimum();
  
  int npar = 17;
  double p[npar];
  p[0] = 150*rebin/10.;  // A_(exp bg)
  p[1] = 200;            // t1/2(exp bg)
  p[2] = 1200*rebin/10.; // A_(30Ne)
  p[3] = 7.3;            // t1/2_(30Ne)
  p[4] = 48.0;           // t1/2_(30Na)
  p[5] = 44.1;           // t1/2_(29Na);
  p[6] = 0.126;          // br_(30Ne_bn);
  p[7] = 30.5;           // t1/2_(28Na);
  p[8] = 0.089;          // br_(30Ne_b2n);
  p[9] = 317;            // t1/2_(30Mg);
  p[10]= 0.3;            // br_(30Na_bn);

  p[11] = 400*rebin/10.; // A_(31Ne);
  p[12] = 3.0;           // t1/2_(31Ne);
  p[13] = 17.4;          //t1/2_(31Na);
  p[14] = 0.5;           //br_(31Ne_bn);
  p[15] = 236;           //t1/2_(31Mg);
  p[16] = 0.37;          //br_(31Na_bn);


  TF1 *fx = new TF1("fx", MyFit1, 0, binnum*rebin/10, npar);
  fx->SetLineColor(kRed);
  fx->SetLineWidth(2);
  fx->SetParName(0, "A(exp_bg)");
  fx->SetParName(1, "t1/2(exp_bg)");
  fx->SetParName(2, "A(30Ne)");
  fx->SetParName(3, "t1/2(30Ne)");
  fx->SetParName(4, "t1/2(30Na)");
  fx->SetParName(5, "t1/2(29Na)");
  fx->SetParName(6, "br(30Ne_bn)");
  fx->SetParName(7, "t1/2(28Na)");
  fx->SetParName(8, "br(30Ne_b2n)");
  fx->SetParName(9, "t1/2(30Mg)");
  fx->SetParName(10,"br(30Na_bn)");
  fx->SetParName(11,"A_(31Ne)");
  fx->SetParName(12,"t1/2(31Ne)");
  fx->SetParName(13,"t1/2(31Na)");
  fx->SetParName(14,"br(31Ne_bn)");
  fx->SetParName(15,"t1/2(31Mg)");
  fx->SetParName(16,"br(31Na_bn)");

  for(int i=0;i<npar;i++){
    fx->SetParameter(i,p[i]);
  }

  double A30neu = 1720*rebin/10.;
  double A30nel = 1000*rebin/10.;
  double A31ne = 300*rebin/10.;

  fx->SetParLimits(0, 0,Ymax);        // A_(exp bg)
  fx->SetParLimits(1, 3e2,1e6);       // t1/2(exp bg)
  fx->SetParLimits(2, A30nel,A30neu); // A_(30Ne)
  fx->SetParLimits(11,A31ne,Ymax);    // A_(31Ne)
  fx->SetParLimits(14,0.4,0.6);       // br_(31Ne_bn)

  fx->FixParameter(14 ,0.53);          // br_(31Ne_bn);
 
  fx->FixParameter(3 ,7.3);        // t1/2_(30Ne);
  fx->FixParameter(4 ,48);         // t1/2_(30Na);
  fx->FixParameter(5 ,44.1);       // t1/2_(29Na);
  fx->FixParameter(6 ,0.126);      // br_(30Ne_bn);
  fx->FixParameter(7 ,30.5);       // t1/2_(28Na);
  fx->FixParameter(8 ,0.089);      // br_(30Ne_b2n);
  fx->FixParameter(9 ,317);        // t1/2_(30Mg);
  fx->FixParameter(10,0.3);        // br_(30Na_bn);
  
  fx->FixParameter(12,3.0);        // t1/2_(31Ne);
  fx->FixParameter(13,17.4);       // t1/2_(31Na);
  fx->FixParameter(15,236);        // t1/2_(31Mg);
  fx->FixParameter(16,0.37);       // br_(31Na_bn);
 
 
  gr->Fit(fx); 
  double chi2 = fx->GetChisquare();
  double ndf = fx->GetNDF();
  for(int i=0;i<npar;i++){
    presult.first.push_back(fx->GetParameter(i));
  }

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
    if((test_chi2 > chi2 && test_chi2<chi2_min) || (test_chi2<0.8) || iteration>100){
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
  double vshift = fx->GetParameter(0);
  double br1 = fx->GetParameter(6);                           //br_(30Ne_bn)
  double br2 = fx->GetParameter(8);                           //br_(30Ne_b2n)
  double br3 = fx->GetParameter(10);                          //br_(30Na_bn)
  double br4 = fx->GetParameter(14);                          //br_(31Ne_bn)
  double br5 = fx->GetParameter(16);                          //br_(31Na_bn)

  TF1 *f0 = new TF1("f0", Draw_fit, 0, binnum*rebin/10, 4);   // exp bg
  f0->SetParameter(0,0);
  f0->SetParameter(1,0);                                      // constant bg
  f0->SetParameter(2,fx->GetParameter(0));                    // A_(exp_bg)
  f0->SetParameter(3,fx->GetParameter(1));                    // t1/2_(exp_bg)

  TF1 *f1 = new TF1("f1", Draw_fit, 0, binnum*rebin/10, 5);   // 30Ne
  f1->SetParameter(0,1);
  f1->SetParameter(1,vshift);                                 // constant bg     
  f1->SetParameter(2,1);                                      // br
  f1->SetParameter(3,fx->GetParameter(2));                    // A_(30Ne)
  f1->SetParameter(4,fx->GetParameter(3));                    // t1/2_(30Ne)

  TF1 *f2 = new TF1("f2", Draw_fit, 0, binnum*rebin/10, 6);   // 30Na<-30Ne
  f2->SetParameter(0,2);
  f2->SetParameter(1,vshift);                                 // constant bg     
  f2->SetParameter(2,(1-br1-br2));                            // br
  f2->SetParameter(3,fx->GetParameter(2));                    // A_(30Ne)
  f2->SetParameter(4,fx->GetParameter(3));                    // t1/2_(30Ne)
  f2->SetParameter(5,fx->GetParameter(4));                    // t1/2_(30Na)

  TF1 *f3 = new TF1("f3", Draw_fit, 0, binnum*rebin/10, 6);   // 29Na<-30Ne
  f3->SetParameter(0,2);
  f3->SetParameter(1,vshift);                                 // constant bg     
  f3->SetParameter(2,br1);                                    // br
  f3->SetParameter(3,fx->GetParameter(2));                    // A_(30Ne)
  f3->SetParameter(4,fx->GetParameter(3));                    // t1/2_(30Ne)
  f3->SetParameter(5,fx->GetParameter(5));                    // t1/2_(29Na)

  TF1 *f4 = new TF1("f4", Draw_fit, 0, binnum*rebin/10, 6);   // 28Na<-30Ne
  f4->SetParameter(0,2);
  f4->SetParameter(1,vshift);                                 // constant bg     
  f4->SetParameter(2,br2);                                    // br
  f4->SetParameter(3,fx->GetParameter(2));                    // A_(30Ne)
  f4->SetParameter(4,fx->GetParameter(3));                    // t1/2_(30Ne)
  f4->SetParameter(5,fx->GetParameter(7));                    // t1/2_(28Na)

  TF1 *f5 = new TF1("f5", Draw_fit, 0, binnum*rebin/10, 7);   // 30Mg<-30Na<-30Ne
  f5->SetParameter(0,3);
  f5->SetParameter(1,vshift);                                 // constant bg     
  f5->SetParameter(2,(1-br3)*(1-br1-br2));                    // br
  f5->SetParameter(3,fx->GetParameter(2));                    // A_(31Ne)
  f5->SetParameter(4,fx->GetParameter(3));                    // t1/2_(31Ne)
  f5->SetParameter(5,fx->GetParameter(4));                   // t1/2_(31Na)
  f5->SetParameter(6,fx->GetParameter(9));                   // t1/2_(31Na)

  TF1 *f6 = new TF1("f6", Draw_fit, 0, binnum*rebin/10, 5);   // 31Ne
  f6->SetParameter(0,1);
  f6->SetParameter(1,vshift);                                 // constant bg     
  f6->SetParameter(2,1);                                      // br
  f6->SetParameter(3,fx->GetParameter(11));                   // A_(31Ne)
  f6->SetParameter(4,fx->GetParameter(12));                   // t1/2_(31Ne)

  TF1 *f7 = new TF1("f7", Draw_fit, 0, binnum*rebin/10, 6);   // 31Na<-31Ne
  f7->SetParameter(0,2);
  f7->SetParameter(1,vshift);                                 // constant bg     
  f7->SetParameter(2,(1-br4));                                // br
  f7->SetParameter(3,fx->GetParameter(11));                   // A_(31Ne)
  f7->SetParameter(4,fx->GetParameter(12));                   // t1/2_(31Ne)
  f7->SetParameter(5,fx->GetParameter(13));                   // t1/2_(31Na)

  TF1 *f8 = new TF1("f8", Draw_fit, 0, binnum*rebin/10, 6);   // 30Na<-31Ne
  f8->SetParameter(0,2);
  f8->SetParameter(1,vshift);                                 // constant bg     
  f8->SetParameter(2,br4);                                    // br
  f8->SetParameter(3,fx->GetParameter(11));                   // A_(31Ne)
  f8->SetParameter(4,fx->GetParameter(12));                   // t1/2_(31Ne)
  f8->SetParameter(5,fx->GetParameter(4));                    // t1/2_(30Na)

  TF1 *f9 = new TF1("f9", Draw_fit, 0, binnum*rebin/10, 7);   // 31Mg<-31Na<-31Ne
  f9->SetParameter(0,3);
  f9->SetParameter(1,vshift);                                 // constant bg     
  f9->SetParameter(2,1*(1-br4));                              // br
  f9->SetParameter(3,fx->GetParameter(11));                   // A_(31Ne)
  f9->SetParameter(4,fx->GetParameter(12));                   // t1/2_(31Ne)
  f9->SetParameter(5,fx->GetParameter(13));                   // t1/2_(31Na)
  f9->SetParameter(6,fx->GetParameter(15));                   // t1/2_(31Mg)

  TF1 *f10 = new TF1("f10", Draw_fit, 0, binnum*rebin/10, 7); // 30Mg<-31Na<-31Ne
  f10->SetParameter(0,3);
  f10->SetParameter(1,vshift);                                 // constant bg     
  f10->SetParameter(2,(1-br5)*(1-br4));                        // br
  f10->SetParameter(3,fx->GetParameter(11));                   // A_(31Ne)
  f10->SetParameter(4,fx->GetParameter(12));                   // t1/2_(31Ne)
  f10->SetParameter(5,fx->GetParameter(13));                   // t1/2_(31Na)
  f10->SetParameter(6,fx->GetParameter(9));                    // t1/2_(30Mg)

  TF1 *f11 = new TF1("f10", Draw_fit, 0, binnum*rebin/10, 7); // 30Mg<-30Na<-31Ne
  f11->SetParameter(0,3);
  f11->SetParameter(1,vshift);                                 // constant bg     
  f11->SetParameter(2,(1-br3)*br4);                            // br
  f11->SetParameter(3,fx->GetParameter(11));                   // A_(31Ne)
  f11->SetParameter(4,fx->GetParameter(12));                   // t1/2_(31Ne)
  f11->SetParameter(5,fx->GetParameter(4));                    // t1/2_(30Na)
  f11->SetParameter(6,fx->GetParameter(9));                    // t1/2_(30Mg)



  f0 ->SetLineColor(kBlack);
  f0 ->SetLineWidth(3);
  f0 ->SetTitle("exp bg");
  f1 ->SetLineColor(30);
  f1 ->SetLineWidth(3);
  f1 ->SetTitle("30Ne");
  f2 ->SetLineColor(2);
  f2 ->SetLineWidth(3);
  f2 ->SetTitle("30Na(<-30Ne)");
  f3 ->SetLineColor(3);
  f3 ->SetLineWidth(3);
  f3 ->SetTitle("29Na(<-30Ne)");
  f4 ->SetLineColor(4);
  f4 ->SetLineWidth(3);
  f4 ->SetTitle("28Na(<-30Ne)");
  f5 ->SetLineColor(5);
  f5 ->SetLineWidth(3);
  f5 ->SetTitle("30Mg(<-30Na<-30Ne)");
  
  f6 ->SetLineColor(6);
  f6 ->SetLineWidth(3);
  f6 ->SetTitle("31Ne");
  f7 ->SetLineColor(7);
  f7 ->SetLineWidth(3);
  f7 ->SetTitle("31Na(<-31Ne)");
  f8 ->SetLineColor(8);
  f8 ->SetLineWidth(3);
  f8 ->SetTitle("30Na(<-31Ne)");
  f9 ->SetLineColor(9);
  f9 ->SetLineWidth(3);
  f9 ->SetTitle("31Mg(<-31Na<-31Ne)");
  f10->SetLineColor(46);
  f10->SetLineWidth(3);
  f10->SetTitle("30Mg(<-31Na<-31Ne)");
  f11->SetLineColor(28);
  f11->SetLineWidth(3);
  f11->SetTitle("30Mg(<-30Na<-31Ne)");
  

  gr->GetListOfFunctions()->Add(f0);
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
  gr->GetListOfFunctions()->Add(f11);

  gr->GetYaxis()->SetRangeUser(0, Ymax*1.05);
  gr->SetTitle(Form("31Ne decay curve fit within %.1fms, bin in %.1fms", (binnum*rebin/10.), (rebin/10.)));

  TCanvas *c = new TCanvas;
  gr->Draw();

  auto legend = new TLegend(0.2,0.7,0.4,0.9);
  legend->SetNColumns(2);
  legend->AddEntry(f0, "exp bg", "l");
  legend->AddEntry(f1, "30Ne", "l");
  legend->AddEntry(f2, "30Na(<-30Ne)", "l");
  legend->AddEntry(f3, "29Na(<-30Ne)", "l");
  legend->AddEntry(f4, "28Na(<-30Ne)", "l");
  legend->AddEntry(f5, "30Mg(<-30Na<-30Ne)", "l");
  legend->AddEntry(f6, "31Ne", "l");
  legend->AddEntry(f7, "31Na(<-31Ne)", "l");
  legend->AddEntry(f8, "30Na(<-31Ne)", "l");
  legend->AddEntry(f9, "31Mg(<-31Na<-31Ne)", "l");
  legend->AddEntry(f10,"30Mg(<-31Na<-31Ne)", "l");
  legend->AddEntry(f11,"30Mg(<-30Na<-31Ne)", "l");
  legend->Draw();




}









