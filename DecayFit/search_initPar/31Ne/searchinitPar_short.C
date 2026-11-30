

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
  //par[0]: A_30Ne
  //par[1]: t1/2_30Ne
  //par[2]: t1/2_30Na
  //par[3]: t1/2_29Na
  //par[4]: br_(30Ne_bn)
  //par[5]: A_exp bg  
  //par[6]: t1/2_exp bg
  //par[7]: A_31Ne
  //par[8]:t1/2_31Ne
  //par[9]:t1/2_31Na
  //par[10]:br_(31Ne_bn)
  //par[11]:br_(31Ne_b2n)

  double par1[2]; //30Ne
  double par20[3]; //30Na_0 <- 30Ne
  double par21[3]; //30Na_1 <- 31Ne
  double par30[3]; //29Na_0 <- 30Ne
  double par31[3]; //29Na_0 <- 31Ne
  double par4[2];  //31Ne
  double par5[3];  //31Na

  //30Ne
  par1[0]=par[0]; //A_(30Ne)
  par1[1]=par[1]; //t1/2(30Ne)
  
  //30Na_0 <- 30Ne
  par20[0]=par[0]; //A_(30Ne)
  par20[1]=par[1]; //t1/2(30Ne) 
  par20[2]=par[2]; //t1/2(30Na)
  
  //30Na_0 <- 31Ne
  par21[0]=par[7];  //A_(31Ne)
  par21[1]=par[8]; //t1/2(31Ne) 
  par21[2]=par[2];  //t1/2(30Na)

  //29Na_0 <- 30Ne
  par30[0]=par[0]; //A_(30Ne)
  par30[1]=par[1]; //t1/2(30Ne)
  par30[2]=par[3]; //t1/2(29Na)
  
  //29Na_0 <- 31Ne
  par31[0]=par[7];  //A_(31Ne)
  par31[1]=par[8];  //t1/2(31Ne)
  par31[2]=par[3];  //t1/2(29Na)
  
  //31Ne
  par4[0]=par[7];  //A_(31Ne)
  par4[1]=par[8];  //t1/2(31Ne)
  
  //31Na <- 31Ne
  par5[0]=par[7];  //A_(31Ne)
  par5[1]=par[8];  //t1/2(31Ne)
  par5[2]=par[9];  //t1/2(31Na)

  double bg = par[5]*TMath::Exp(-0.693/par[6]*x[0]);
  
  double value = bg                                                         //exp bg
               + Bateman(x, par1,1)                                         //30Ne
               + (1-par[4])*Bateman(x,par20,2)                              //30Na(30Ne)
               + par[10]*Bateman(x,par21,2)                                 //30Na(31Ne)                 
               + par[4]*Bateman(x,par30,2)                                  //29Na(30Ne)
               + Bateman(x, par4,1)                                         //31Ne
               + (1-par[10]-par[11])*Bateman(x,par5,2)                      //31Na(31Ne)
               + par[11]*Bateman(x,par31,2);                                //29Na(31Ne)
  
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
  for(int i=2;i<=binnum;i++){ //i=2 to skip 1st bin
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
  
  int npar = 12;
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
  
  p[0] = 2000*rebin/10; //A_30Ne
  p[1] = 7.4;           //t1/2_30Ne
  p[2] = 48;            //t1/2_30Na
  p[3] = 44;            //t1/2_29Na
  p[4] = 0.1;           //br_(30Ne_bn)
  p[5] = 276*rebin/20;  //A_exp bg  
  p[6] = 7144;          //t1/2_exp bg
  p[7] = 900*rebin/20;  //A_31Ne
  p[8]= 2.2;           //t1/2_31Ne
  p[9]= 17.4;          //t1/2_31Na
  p[10]= 0.5;           //br_(31Ne_bn)
  p[11]= 0.2;           //br_(31Ne_b2n)

  TF1 *fx = new TF1("fx",MYFit,0,binnum*rebin/10,npar);
  fx->SetParName(0 ,"A(30Ne)");
  fx->SetParName(1 ,"t1/2(30Ne)");
  fx->SetParName(2 ,"t1/2(30Na)");
  fx->SetParName(3 ,"t1/2(29Na)");
  fx->SetParName(4 ,"br(30Ne_bn)");
  fx->SetParName(5 ,"A(exp_bg)");
  fx->SetParName(6 ,"t1/2(exp_bg)");
  fx->SetParName(7 ,"A(31Ne)");
  fx->SetParName(8 ,"t1/2(31Ne)");
  fx->SetParName(9 ,"t1/2(31Na)");
  fx->SetParName(10,"br(31Ne_bn)");
  fx->SetParName(11,"br(31Ne_b2n)");

  for(int i=0;i<npar;i++){
    fx->SetParameter(i,p[i]);
  }
  fx->SetParLimits(0 ,0,Ymax);                                                 
  fx->SetParLimits(1 ,5,9);        
  fx->SetParLimits(2 ,46,50);       
  fx->SetParLimits(3 ,43,45);        
  fx->SetParLimits(4 ,0,1);        
  fx->SetParLimits(5 ,0,Ymax);         
  fx->SetParLimits(6 ,0,100000);         
  fx->SetParLimits(7 ,0,Ymax);         
  fx->SetParLimits(8 ,1,4);         
  fx->SetParLimits(9 ,15,19);         
  fx->SetParLimits(10,0.1,0.99);         
  fx->SetParLimits(11,0.1,0.99);         
  
  fx->FixParameter(1,  7.4);
  fx->FixParameter(2,  48);
  fx->FixParameter(3,  44.1);
  fx->FixParameter(4,  0.11190053);
  //fx->FixParameter(8, 2.7);
  fx->FixParameter(9, 17.4);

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
    
    fx->SetParLimits(0 ,0,Ymax);                                                 
    fx->SetParLimits(1 ,5,9);        
    fx->SetParLimits(2 ,46,50);       
    fx->SetParLimits(3 ,43,45);        
    fx->SetParLimits(4 ,0,1);        
    fx->SetParLimits(5 ,0,Ymax);         
    fx->SetParLimits(6 ,0,100000);         
    fx->SetParLimits(7 ,0,Ymax);         
    fx->SetParLimits(8 ,1,4);         
    fx->SetParLimits(9 ,15,19);         
    fx->SetParLimits(10,0.1,0.99);         
    fx->SetParLimits(11,0.1,0.99);         
    
    fx->FixParameter(1,  7.4);
    fx->FixParameter(2,  48);
    fx->FixParameter(3,  44.1);
    fx->FixParameter(4,  0.11190053);
    //fx->FixParameter(8, 2.7);
    fx->FixParameter(9, 17.4);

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
          printf("%s = %f\n", fx->GetParName(i),presult.first[i]);
        }
      }else{
        printf("chi2 = %f\n", chi2);
        for(int i=0;i<npar;i++){
          printf("%s = %f\n", fx->GetParName(i),presult.first[i]);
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
  
  TF1 *f0 = new TF1("f0","[0]",0,binnum*rebin/10);       // constant bg
  f0->SetParameter(0,p.first[7]);

  TF1 *f1 = new TF1("f1",Draw_fit,0,binnum*rebin/10,4);  // total bg
  f1->SetParameter(0,0);                                 // return parent curve
  f1->SetParameter(1,p.first[7]);                        // offset
  f1->SetParameter(2,p.first[8]);                        // slope
  f1->SetParameter(3,p.first[9]);                        // quad

  TF1 *f2 = new TF1("f2",Draw_fit,0,binnum*rebin/10,5);  // 30Ne
  f2->SetParameter(0,1);                                 // return parent curve
  f2->SetParameter(1,p.first[7]);                        // constant bg
  f2->SetParameter(2,1);                                 // braching ratio
  f2->SetParameter(3,p.first[0]);                        // actvity
  f2->SetParameter(4,p.first[1]);                        // parent t1/2

  TF1 *f3 = new TF1("f3",Draw_fit,0,binnum*rebin/10,6);  // 30Na
  f3->SetParameter(0,2);                                 // model choose 
  f3->SetParameter(1,p.first[7]);                        // constant bg
  f3->SetParameter(2,1-p.first[5]);                      // branching ratio
  f3->SetParameter(3,p.first[0]);                        // acitivity
  f3->SetParameter(4,p.first[1]);                        // parent(30Ne) t1/2
  f3->SetParameter(5,p.first[2]);                        // daughter(30Na) t1/2

  TF1 *f4 = new TF1("f4",Draw_fit,0,binnum*rebin/10,6);  // 29Na
  f4->SetParameter(0,2);                                 // return grand curve
  f4->SetParameter(1,p.first[7]);                        // constant bg
  f4->SetParameter(2,p.first[5]);                        // braching ratio
  f4->SetParameter(3,p.first[0]);                        // activity
  f4->SetParameter(4,p.first[1]);                        // parent(30Ne) t1/2
  f4->SetParameter(5,p.first[3]);                        // daughter(29Na) t1/2

  TF1 *f5 = new TF1("f5",Draw_fit,0,binnum*rebin/10,7);  // 30Mg
  f5->SetParameter(0,3);                                 // return daughter curve
  f5->SetParameter(1,p.first[7]);                        // constant bg
  f5->SetParameter(2,(1-p.first[5])*(1-p.first[6]));     // branching ratio
  f5->SetParameter(3,p.first[0]);                        // activity
  f5->SetParameter(4,p.first[1]);                        // parent(30Ne) t1/2
  f5->SetParameter(5,p.first[2]);                        // daughter(30Na) 1/2
  f5->SetParameter(6,p.first[4]);                        // grand(30Mg) t1/2

  f0->SetLineWidth(4);
  f0->SetTitle("flat bg");
  f1->SetLineColor(kBlue);
  f1->SetLineWidth(4);
  f1->SetTitle("bg");
  f2->SetLineColor(kGreen);
  f2->SetLineWidth(4);
  f2->SetTitle("30Ne");
  f3->SetLineColor(kViolet);
  f3->SetLineWidth(4);
  f3->SetTitle("30Na");
  f4->SetLineColor(kCyan);
  f4->SetLineWidth(4);
  f4->SetTitle("29Na");
  f5->SetLineColor(kBlack);
  f5->SetLineWidth(4);
  f5->SetTitle("30Mg");

  //gStyle->SetOptStat(0);
  //gStyle->SetOptFit(0);

  gr->GetListOfFunctions()->Add(f0);
  gr->GetListOfFunctions()->Add(f1);
  gr->GetListOfFunctions()->Add(f2);
  gr->GetListOfFunctions()->Add(f3);
  gr->GetListOfFunctions()->Add(f4);
  gr->GetListOfFunctions()->Add(f5);

  gr->GetYaxis()->SetRangeUser(Ymin*0.95, Ymax*1.05);

  TCanvas *c = new TCanvas;
  gr->Draw();
  
  auto legend = new TLegend(0.2,0.7,0.4,0.9);
  legend->SetNColumns(2);
  legend->AddEntry(f0, "flat bg", "l");
  legend->AddEntry(f1, "exp bg", "l");
  legend->AddEntry(f2, "30Ne", "l");
  legend->AddEntry(f3, "30Na", "l");
  legend->AddEntry(f4, "29Na", "l");
  legend->AddEntry(f5, "30Mg", "l");
  legend->Draw();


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

    tempgr[i]->GetListOfFunctions()->Add(f0[i]);
    tempgr[i]->GetListOfFunctions()->Add(f1[i]);
    tempgr[i]->GetListOfFunctions()->Add(f2[i]);
    tempgr[i]->GetListOfFunctions()->Add(f3[i]);
    tempgr[i]->GetListOfFunctions()->Add(f4[i]);
    tempgr[i]->GetListOfFunctions()->Add(f5[i]);

    //tempgr[i]->GetYaxis()->SetRangeUser(p[i].first[7]*0.9, Ymax*1.003);
    

    c->cd(i+1);
    tempgr[i]->Draw();
 
    legend[i] = new TLegend(0.7,0.7,0.9,0.9);
    legend[i]->AddEntry(f0[i], "flat bg", "l");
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


