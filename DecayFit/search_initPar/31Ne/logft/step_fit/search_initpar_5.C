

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
//============= constant + exp(bg) + exp(31Ne) + exp(30Ne) =============//
double MyFit1(double *x, double *par){

  //par[0]: A_(flat_bg);  = ?
  //par[1]: A_(30Ne);     = ?
  //par[2]: t1/2_(30Ne);  = 7.3
  //par[3]: A_(31Ne);     = ? 
  //par[4]: t1/2_(31Ne);  = 3
  //par[5]: t1/2_(30Na);  = 48
  //par[6]: br_(30Ne_bn); = 0.126
  //par[7]: t1/2_(29Na);  = 44.1
  //par[8]: t1/2_(31Na);  = 17.4
  //par[9]: br_(31Ne_bn); = 0.6(estimated based gam counts, 373+2543only for 31na)
 

  double bg = par[0];
  double par1[2];   //30Ne
  double par2[2];   //31Ne
  double par3[3];   //30Na(<-30Ne)
  double par4[3];   //29Na(<-30Ne)
  double par5[3];   //31Na(<-31Ne)
  double par6[3];   //30Na(<-31Ne)

  // 30Ne
  par1[0] = par[1]; //A_(30Ne)
  par1[1] = par[2]; //t1/2_(30Ne)

  // 31Ne
  par2[0] = par[3]; //A_(31Ne)
  par2[1] = par[4]; //t1/2_(31Ne)

  // 30Na(<-30Ne)
  par3[0] = par[1]; //A_(30Ne)
  par3[1] = par[2]; //t1/2_(30Ne)
  par3[2] = par[5]; //t1/2_(30Na)

  // 29Na(<-30Ne)
  par4[0] = par[1]; //A_(30Ne)
  par4[1] = par[2]; //t1/2_(30Ne)
  par4[2] = par[7]; //t1/2_(30Na)

  // 31Na(<-31Ne)
  par5[0] = par[3]; //A_(31Ne)
  par5[1] = par[4]; //t1/2_(31Ne)
  par5[2] = par[8]; //t1/2_(30Na)

  // 31Na(<-31Ne)
  par6[0] = par[3]; //A_(31Ne)
  par6[1] = par[4]; //t1/2_(31Ne)
  par6[2] = par[5]; //t1/2_(30Na)

  double value = bg
               + Bateman(x,par1,1)                                  //30Ne
               + Bateman(x,par2,1)                                  //31Ne
               + (1-par[6])*Bateman(x,par3,2)                       //30Na(<-30Ne)
               + par[6]*Bateman(x,par4,2)                          //29Na(<-30Ne)
               + (1-par[9])*Bateman(x,par5,2)                       //31Na(<-31Ne)
               + par[9]*Bateman(x,par6,2);                          //30Na(<-31Ne)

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
  
  int npar = 10;
  double p[npar];
  p[0] = 140*rebin/10.;  // A_(flat bg)
  p[1] = 1200*rebin/10.; // A_(30Ne)
  p[2] = 7.3;            // t1/2_(30Ne)
  p[3] = 400*rebin/10.;  // A_(31Ne);
  p[4] = 3.0;            // t1/2_(31Ne);
  p[5] = 48.;            // t1/2_(30Na);
  p[6] = 0.126;          // br_(30Ne_bn);
  p[7] = 44.1;           // t1/2_(29Na);
  p[8] = 17.4;           // t1/2_(31Na);
  p[9] = 0.6;            // br_(31Ne_bn);


  TF1 *fx = new TF1("fx", MyFit1, 0, binnum*rebin/10, npar);
  fx->SetLineColor(kRed);
  fx->SetLineWidth(2);
  fx->SetParName(0, "A(flat_bg)");
  fx->SetParName(1, "A(30Ne)");
  fx->SetParName(2, "t1/2(30Ne)");
  fx->SetParName(3, "A_(31Ne)");
  fx->SetParName(4, "t1/2(31Ne)");
  fx->SetParName(5, "t1/2(30Na)");
  fx->SetParName(6, "br(30Ne_bn)");
  fx->SetParName(7, "t1/2(29Na)");
  fx->SetParName(8, "t1/2(31Na)");
  fx->SetParName(9, "br(31Ne_bn)");

  for(int i=0;i<npar;i++){
    fx->SetParameter(i,p[i]);
  }

  double A30neu = 1720*rebin/10.;
  double A30nel = 950*rebin/10.;
  double A31ne = 400*rebin/10.;
  double bgu = 200*rebin/10.;
  double bgl = 100*rebin/10.;

  fx->SetParLimits(0, bgl,bgu);     // A_(flat bg)
  fx->SetParLimits(1, A30nel, A30neu);      // A_(30Ne)
  fx->SetParLimits(3, A31ne,Ymax);      // A_(31Ne)
 
  fx->FixParameter(2, 7.3);         // t1/2_(30Ne);
  fx->FixParameter(4, 3.0);         // t1/2_(31Ne);
  fx->FixParameter(5, 48.);         // t1/2_(30Na);
  fx->FixParameter(6, 0.126);       // br_(30Ne_bn);
  fx->FixParameter(7, 44.1);        // t1/2_(29Na);
  fx->FixParameter(8, 17.4);        // t1/2_(31Na);
  fx->FixParameter(9, 0.6);         // br_(31Ne_bn);
 
 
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
  double br2 = fx->GetParameter(9);                           //br_(31Ne_bn) 
 
  TF1 *fbg = new TF1("fbg", "[0]", 0, binnum*rebin/10);       // flat bg
  fbg->SetParameter(0,vshift);                      

  TF1 *f1 = new TF1("f1", Draw_fit, 0, binnum*rebin/10, 5);   // 30Ne
  f1->SetParameter(0,1);
  f1->SetParameter(1,vshift);                                 // constant bg     
  f1->SetParameter(2,1);                                      // br
  f1->SetParameter(3,fx->GetParameter(1));                    // A_(30Ne)
  f1->SetParameter(4,fx->GetParameter(2));                    // t1/2_(30Ne)

  TF1 *f2 = new TF1("f2", Draw_fit, 0, binnum*rebin/10, 5);   // 31Ne
  f2->SetParameter(0,1);
  f2->SetParameter(1,vshift);                                 // constant bg     
  f2->SetParameter(2,1);                                      // br
  f2->SetParameter(3,fx->GetParameter(3));                    // A_(31Ne)
  f2->SetParameter(4,fx->GetParameter(4));                    // t1/2_(31Ne)

  TF1 *f3 = new TF1("f3", Draw_fit, 0, binnum*rebin/10, 6);   // 30Na<-30Ne
  f3->SetParameter(0,2);
  f3->SetParameter(1,vshift);                                 // constant bg     
  f3->SetParameter(2,(1-br1));                                // br
  f3->SetParameter(3,fx->GetParameter(1));                    // A_(30Ne)
  f3->SetParameter(4,fx->GetParameter(2));                    // t1/2_(30Ne)
  f3->SetParameter(5,fx->GetParameter(5));                    // t1/2_(30Na)

  TF1 *f4 = new TF1("f4", Draw_fit, 0, binnum*rebin/10, 6);   // 29Na<-30Ne
  f4->SetParameter(0,2);
  f4->SetParameter(1,vshift);                                 // constant bg     
  f4->SetParameter(2,br1);                                    // br
  f4->SetParameter(3,fx->GetParameter(1));                    // A_(30Ne)
  f4->SetParameter(4,fx->GetParameter(2));                    // t1/2_(30Ne)
  f4->SetParameter(5,fx->GetParameter(7));                    // t1/2_(29Na)

  TF1 *f5 = new TF1("f5", Draw_fit, 0, binnum*rebin/10, 6);   // 31Na<-31Ne
  f5->SetParameter(0,2);
  f5->SetParameter(1,vshift);                                 // constant bg     
  f5->SetParameter(2,(1-br2));                                // br
  f5->SetParameter(3,fx->GetParameter(3));                    // A_(31Ne)
  f5->SetParameter(4,fx->GetParameter(4));                    // t1/2_(31Ne)
  f5->SetParameter(5,fx->GetParameter(8));                    // t1/2_(31Na)

  TF1 *f6 = new TF1("f6", Draw_fit, 0, binnum*rebin/10, 6);   // 30Na<-31Ne
  f6->SetParameter(0,2);
  f6->SetParameter(1,vshift);                                 // constant bg     
  f6->SetParameter(2,br2);                                    // br
  f6->SetParameter(3,fx->GetParameter(3));                    // A_(31Ne)
  f6->SetParameter(4,fx->GetParameter(4));                    // t1/2_(31Ne)
  f6->SetParameter(5,fx->GetParameter(5));                    // t1/2_(30Na)

  fbg ->SetLineColor(kBlack);
  fbg ->SetLineWidth(3);
  fbg ->SetTitle("flat bg");
  f1 ->SetLineColor(30);
  f1 ->SetLineWidth(3);
  f1 ->SetTitle("30Ne");
  f2 ->SetLineColor(2);
  f2 ->SetLineWidth(3);
  f2 ->SetTitle("31Ne");
  f3 ->SetLineColor(3);
  f3 ->SetLineWidth(3);
  f3 ->SetTitle("30Na(<-30Ne)");
  f4 ->SetLineColor(4);
  f4 ->SetLineWidth(3);
  f4 ->SetTitle("29Na(<-30Ne)");
  f5 ->SetLineColor(5);
  f5 ->SetLineWidth(3);
  f5 ->SetTitle("31Na(<-31Ne)");
  f6 ->SetLineColor(6);
  f6 ->SetLineWidth(3);
  f6 ->SetTitle("30Na(<-31Ne)");
  

  gr->GetListOfFunctions()->Add(fbg);
  gr->GetListOfFunctions()->Add(f1);
  gr->GetListOfFunctions()->Add(f2);
  gr->GetListOfFunctions()->Add(f3);
  gr->GetListOfFunctions()->Add(f4);
  gr->GetListOfFunctions()->Add(f5);
  gr->GetListOfFunctions()->Add(f6);

  gr->GetYaxis()->SetRangeUser(vshift*0.1, Ymax*1.05);
  gr->SetTitle(Form("31Ne decay curve fit within %.1fms, bin in %.1fms", (binnum*rebin/10.), (rebin/10.)));

  TCanvas *c = new TCanvas;
  gr->Draw();

  auto legend = new TLegend(0.2,0.7,0.4,0.9);
  legend->SetNColumns(2);
  legend->AddEntry(fbg, "flat bg", "l");
  legend->AddEntry(f1, "30Ne", "l");
  legend->AddEntry(f2, "31Ne", "l");
  legend->AddEntry(f3, "30Na(<-30Ne)", "l");
  legend->AddEntry(f4, "29Na(<-30Ne)", "l");
  legend->AddEntry(f5, "31Na(<-31Ne)", "l");
  legend->AddEntry(f6, "30Na(<-31Ne)", "l");
  legend->Draw();

  double twindow = 25;
  double n_30ne   = f1->Integral(0,twindow) - vshift*twindow;
  double n_31ne   = f2->Integral(0,twindow) - vshift*twindow;
  double n_30na_0 = f3->Integral(0,twindow) - vshift*twindow;
  double n_29na_0 = f4->Integral(0,twindow) - vshift*twindow;
  double n_31na_1 = f5->Integral(0,twindow) - vshift*twindow;
  double n_30na_1 = f6->Integral(0,twindow) - vshift*twindow;

  std::cout << std::endl;
  std::cout << "time window = 25ms" <<std::endl;
  std::cout << "N(30Ne)       = " << n_30ne   << std::endl;
  std::cout << "N(31Ne)       = " << n_31ne   << std::endl;
  std::cout << "N(30Na<-30Ne) = " << n_30na_0 << std::endl;
  std::cout << "N(29Na<-30Ne) = " << n_29na_0 << std::endl;
  std::cout << "N(31Na<-31Ne) = " << n_31na_1 << std::endl;
  std::cout << "N(30Na<-31Ne) = " << n_30na_1 << std::endl;

  double fitwindow   = binnum*rebin/10.;
  double fit_tot     = fx->Integral(0,fitwindow) - vshift*fitwindow;
  double fit_30ne    = f1->Integral(0,fitwindow) - vshift*fitwindow;
  double fit_31ne    = f2->Integral(0,fitwindow) - vshift*fitwindow;
  double fit_30na_0  = f3->Integral(0,fitwindow) - vshift*fitwindow;
  double fit_29na_0  = f4->Integral(0,fitwindow) - vshift*fitwindow;
  double fit_31na_1  = f5->Integral(0,fitwindow) - vshift*fitwindow;
  double fit_30na_1  = f6->Integral(0,fitwindow) - vshift*fitwindow;

  std::cout << std::endl;
  std::cout << "time window = " << fitwindow << "ms" <<std::endl;
  std::cout << "N(30Ne)       = "          << fit_30ne    << std::endl;
  std::cout << "N(31Ne)       = "          << fit_31ne    << std::endl;
  std::cout << "N(30Na<-30Ne) = "          << fit_30na_0  << std::endl;
  std::cout << "N(29Na<-30Ne) = "          << fit_29na_0  << std::endl;
  std::cout << "N(31Na<-31Ne) = "          << fit_31na_1  << std::endl;
  std::cout << "N(30Na<-31Ne) = "          << fit_30na_1  << std::endl;

}









