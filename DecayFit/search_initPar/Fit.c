//Basic usage
//grutinizer -g file_with_geant_histograms.root file_with_data_to_fit.root
//.L Fit.c
//grab data histogram to fit h=GrabHist()
//h->Fit(sum) to fit data histrogram
//repeat h->Fit(sum) several times until fit converges
//sum.Draw("same") to draw individual components of fit


{
  //These histograms from Geant4 simulations were all added to the same file file_with_geant_histograms.root in usage above
  //file0 here since loaded file_with_geant_histograms.root first
  GH1D g1(*((TH1*)_file0->Get("38S_1292"))); 
  GH1D g2(*((TH1*)_file0->Get("38S_1513")));
  GH1D g3(*((TH1*)_file0->Get("38S_2508")));
  GH1D g4(*((TH1*)_file0->Get("bg_511")));
  GH1D g5(*((TH1*)_file0->Get("bg_1460")));
  

  g1.Rebin(8); //from 8192 to 512 (binning chosen for data histrogram to be fit) 
  g2.Rebin(8);
  g3.Rebin(8);
  g4.Rebin(8);
  g5.Rebin(8);
  

  //ConstructTF1() for just scaling histograms, ConstructTF1_shift() for scaling and applying + or - energy offset to histrograms
  //Turns histograms into TF1 fit functions using ParamFunctor class
  TF1 *f1 = g1.ConstructTF1_shift();
  TF1 *f2 = g2.ConstructTF1_shift();
  TF1 *f3 = g3.ConstructTF1_shift();
  TF1 *f4 = g4.ConstructTF1_shift();
  TF1 *f5 = g5.ConstructTF1_shift();


  //first exponential for bg 1/(1 + TMath::Exp(-(x-150) / (80/2.355))) applies diffuse energy threshold
  TF1 *f15 = new TF1("f15","1/(1 + TMath::Exp(-(x-150) / (80/2.355)))*[0]*TMath::Exp([1]*x)",0,8192);
  f15->SetParameter(0,400);
  f15->SetParLimits(0,0,1000000);
  f15->SetParameter(1,-0.0024774);
  f15->SetParLimits(1,-0.0024774*10,-0.0024774*0.1);

  //second exponential for bg
  TF1 *f16 = new TF1("f16","1/(1 + TMath::Exp(-(x-150) / (80/2.355)))*[0]*TMath::Exp([1]*x)",0,8192);
  f16->SetParameter(0,200);
  f16->SetParLimits(0,0,1000000);
  f16->SetParameter(1,-0.000519906);
  f16->SetParLimits(1,-0.000519906*10,-0.000519906*0.1);

 
  //Add TF1s from geant4 histograms and exponential bg together
  TF1Sum sum;
  sum.AddTF1(f1);
  sum.AddTF1(f2);
  sum.AddTF1(f3);
  sum.AddTF1(f4);
  sum.AddTF1(f5);
  sum.AddTF1(f15);
  sum.AddTF1(f16);


  sum.GetFunc()->SetNpx(8192);
  sum.GetFunc()->SetParameter(0,0.1); //initial scaling for f1
  sum.GetFunc()->SetParLimits(0,0.000001,100); //scaling  limits for f1
  sum.GetFunc()->SetParameter(1,0.0); //initial energy shift for f1
  sum.GetFunc()->SetParLimits(1,-15.0,15.0); //energy shift limits for f1

  sum.GetFunc()->SetParameter(2,0.1); //initial scaling for f2
  sum.GetFunc()->SetParLimits(2,0.000001,100); //scaling limits for f2
  sum.GetFunc()->SetParameter(3,0.0); //initial energy shift for f2
  sum.GetFunc()->SetParLimits(3,-15.0,15.0); //energy shift limits for f2

  sum.GetFunc()->SetParameter(4,0.1); //initial scaling for f3
  sum.GetFunc()->SetParLimits(4,0.000001,100); //scaling limits for f3
  sum.GetFunc()->SetParameter(5,0.0); //initial energy shift for f3
  sum.GetFunc()->SetParLimits(5,-15.0,15.0); //energy shift limits for f3
  
  sum.GetFunc()->SetParameter(6,0.1); //initial scaling for f4
  sum.GetFunc()->SetParLimits(6,0.000001,100); //scaling limits for f4
  sum.GetFunc()->SetParameter(7,0.0); //initial energy shift for f4
  sum.GetFunc()->SetParLimits(7,-15.0,15.0); //energy shift limits for f4

  sum.GetFunc()->SetParameter(8,0.1); //initial scaling for f5
  sum.GetFunc()->SetParLimits(8,0.000001,100); //scaling limits for f5
  sum.GetFunc()->SetParameter(9,0.0); //initial energy shift for f5
  sum.GetFunc()->SetParLimits(9,-15.0,15.0); //energy shift limits for f5


  f1->Print("V");
  sum.Print("V");

  //std::cout << "Ndim: " << sum.GetNdim() << std::endl;
  //std::cout << "NDF: " << sum.GetNDF() << std::endl;
  std::cout << "NPar: " << sum.GetNpar() << std::endl;

  //sum.SetLineColor(kRed);

}
