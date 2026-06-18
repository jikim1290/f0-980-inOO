Double_t threshold = 0.139570*2.;
double PhaseSpaceFactor(double x, double T, double pT){
 return ( x / ( sqrt( pow(x,2) + pow(pT,2) ) ) ) * exp( -sqrt( pow(x,2) + pow(pT,2) )/T );
}

double Width(double x, double M0, double Gam0, int Spin){
 double w = pow( (x*x - threshold*threshold)/(M0*M0 - threshold*threshold),0.5+(double)Spin )*Gam0*M0/x;
 return w;
}

double breitWigner(double x, double Amp, double M0, double Gam0, int Spin){
 double br = Amp*x*M0*Width(x, M0, Gam0, Spin);
 br /= ( pow(M0*M0-x*x,2) + M0*M0*pow(Width(x, M0, Gam0, Spin),2) );
 return br;
}
double background(double x, double ind, double b1, double b2){
 double bg = pow(x-threshold,ind)*exp( b1*(x-threshold) + b2*pow(x-threshold,2) );
 return bg;
}
double breitWigner_f0(double *x, double* par){
 return breitWigner(x[0], par[1], par[0], par[2], 0);
}
double sfit(double *x, double* par){

 double bgA = par[0];
 double bgind = par[1];
 double bgb1 = par[2];
 double bgb2 = par[3];

 double f0m = par[4];
 double f0A = par[5];
 double f0g = par[6];
 int f0s = 0;

 double f2m = par[7];
 double f2A = par[8];
 double f2g = par[9];
 int f2s = 2;

 double rhom = par[10];
 double rhoA = par[11];
 double rhog = par[12];
 int rhos = 1;

 double T = par[13];
 double pT = par[14];

 double breitWigner_f0  = breitWigner(x[0],f0A,f0m,f0g,f0s);
 double breitWigner_f2  = breitWigner(x[0],f2A,f2m,f2g,f2s);
 double breitWigner_rho  = breitWigner(x[0],rhoA,rhom,rhog,rhos);

 double bgfunc = bgA*background(x[0],bgind,bgb1,bgb2);

 return ( breitWigner_f0 + breitWigner_f2 + breitWigner_rho )*PhaseSpaceFactor(x[0],T,pT) + bgfunc;
// return breitWigner_f0 + breitWigner_f2 + breitWigner_rho + bgfunc;
}

double calculateError(TF1* fitFunc, double ep = 1e-3, double xmin = 0.9, double xmax = 1.1){
 const int f0Par[3] = {4, 5, 6}; // mass, amp, width

 TF1* f0Func = new TF1(Form("f0Eps_tmp_%p", fitFunc), sfit, 0.7, 1.8, 15);
 for(int p=0;p<15;p++){
    f0Func->SetParameter(p, fitFunc->GetParameter(p));
 }
 f0Func->SetParameter(0, 0.0);
 f0Func->SetParameter(8, 0.0);
 f0Func->SetParameter(11, 0.0);

 double y0 = f0Func->Integral(xmin, xmax);
 double err2 = 0.0;
 for(int a=0;a<3;a++){
    int ipar = f0Par[a];

    double p0 = fitFunc->GetParameter(ipar);
    double eperr = fitFunc->GetParError(ipar);
	cout << "eperr: " << eperr << endl;

    f0Func->SetParameter(ipar, p0 + ep);
    double yPlus = f0Func->Integral(xmin, xmax);

    f0Func->SetParameter(ipar, p0 - ep);
    double yMinus = f0Func->Integral(xmin, xmax);

    f0Func->SetParameter(ipar, p0);

    double dyPlus = fabs(yPlus - y0);
    double dyMinus = fabs(yMinus - y0);
    cout << dyPlus << ", " << dyMinus << endl;

	double dy = 0.5 * (dyPlus + dyMinus) * eperr / ep;
    err2 += dy * dy;
	cout << dy << endl;
 }
 delete f0Func;
 cout << sqrt(err2) << endl;
 return sqrt(err2);
}

void Fit(){
 TFile* fin = new TFile("LS_sub_Out.root","read");

 const int ncent = 3;
 double m_min[ncent] = {0, 10, 30};
 double m_max[ncent] = {10, 30, 50};

 const int npt = 5;
 double p_min[npt] = {0.0, 1.0, 2.0, 3.0, 5.0};
 double p_max[npt] = {1.0, 2.0, 3.0, 5.0, 10.0};

 const int nep = 1;

 TH1D* hMassSub[ncent][npt][nep];
 TF1* fitBin[ncent][npt][nep];
 TF1* fitBinComp[ncent][npt][nep][4];
 TFitResultPtr fresults[ncent][npt][nep];

 int MagIndex[4] = {0,5,8,11};
 int lcolor[4] = {46, 30, 41, 28};
 double BGAmpMin = 1e2*2.0*1e2;
 double BGAmpMax = 3e9*2.0*1e2;

 double BGSlopeMin = -2.5;
 double BGSlopeMax = 3.0;

 double BGInd1Min = -5.0;
 double BGInd1Max = 5.0;

 double BGInd2Min = -0.5;
 double BGInd2Max = 5.0;

 double f0MassMinRange = 0.95;
 double f0MassMaxRange = 1.0;

 double f0AmpMin = 1.0*2.0;
 double f0AmpMax = 1e8*2.0;

 double f0WMin = 0.01;
 double f0WMax = 0.10;

 double f2MassMinRange = 1.2755-0.0012*0.002;
 double f2MassMaxRange = 1.2755+0.0012*0.002;

 double f2AmpMin = 1.0*2.0;
 double f2AmpMax = 1e8*2.0;

 double f2WMin = 0.1867-0.0024*0.02;
 double f2WMax = 0.1867+0.0029*0.02;

 double rhoAmpMin = 1.0*2.0;
 double rhoAmpMax = 1e8*2.0;

 double rhoMassMin = 0.7752;
 double rhoMassMax = 0.7754;

 double rhoWMin = 0.1491-0.00009;
 double rhoWMax = 0.1491+0.00009;

 TCanvas* c = new TCanvas("c","c",800,600);
 gPad->SetLeftMargin(0.14);
 gPad->SetBottomMargin(0.14);
 gPad->SetRightMargin(0.03);
 gPad->SetTopMargin(0.07);
 gPad->SetTicks();
 gStyle->SetOptStat(0);

 TLegend* leg = new TLegend(0.45,0.4,0.95,0.95);
 leg->SetTextFont(43);
 leg->SetTextSize(26);
 leg->SetLineWidth(0.0);
 leg->SetFillStyle(0);

 TFile* forg = new TFile("data/AnalysisResults_OO.root", "read");
 TH1F* hcent = (TH1F*)forg->Get("f0980pbpbanalysis/EventQA/CentDist_AC");

 float nevt[ncent];
 for(int i=0;i<ncent;i++){
	nevt[i] = hcent->Integral(hcent->GetXaxis()->FindBin(m_min[i]+1e-5), hcent->GetXaxis()->FindBin(m_max[i]-1e-5));
    for(int j=0;j<npt;j++){
        for(int l=0;l<nep;l++){
//			if( i!=0 || j!=0 || l!=0 ) continue;

            hMassSub[i][j][l] = (TH1D*)fin->Get(Form("hInvMass_sub_%d_%d",i,j));
//            hMassSub[i][j][l]->Rebin(2);

            fitBin[i][j][l] = new TF1(Form("f1_%d_%d_%d",i,j,l),sfit,0.7,1.8,15);

            for(int k=0;k<4;k++){
                fitBinComp[i][j][l][k] =
                    new TF1(Form("f1comp_%d_%d_%d_%d",i,j,l,k),sfit,0.7,1.8,15);
            }

            fitBin[i][j][l]->FixParameter(13, 0.160);
            fitBin[i][j][l]->FixParameter(14, (p_min[j]+p_max[j])/2.);

            fitBin[i][j][l]->SetParameter(1, 2.0);
            fitBin[i][j][l]->SetParameter(2, -4.0);
            fitBin[i][j][l]->SetParameter(3, 0.0);

            fitBin[i][j][l]->SetParLimits(0,hMassSub[i][j][l]->GetMaximum()*0.1,BGAmpMax);
            fitBin[i][j][l]->SetParLimits(1,BGSlopeMin,BGSlopeMax);
            fitBin[i][j][l]->SetParLimits(2,BGInd1Min,BGInd1Max);
            fitBin[i][j][l]->SetParLimits(3,BGInd2Min,BGInd2Max);

            fitBin[i][j][l]->SetParLimits(4,f0MassMinRange,f0MassMaxRange);
            fitBin[i][j][l]->SetParLimits(6,0.01,0.1);

            fitBin[i][j][l]->SetParLimits(7,f2MassMinRange,f2MassMaxRange);
            fitBin[i][j][l]->SetParLimits(9,f2WMin,f2WMax);

            fitBin[i][j][l]->SetParLimits(10,rhoMassMin,rhoMassMax);
            fitBin[i][j][l]->SetParLimits(12,rhoWMin,rhoWMax);

            if(j==0){
                f0AmpMin = 1.0*2.0*1e2;
                f0AmpMax = 1e8*2.0*1e2;
                f2AmpMin = 1.0*2.0*1e2;
                f2AmpMax = 1e8*2.0*1e2;
                rhoAmpMin = 1.0*2.0*1e2;
                rhoAmpMax = 1e8*2.0*1e2;
            } else if(j>0 && l==0){
                f0AmpMin *= PhaseSpaceFactor(1, 0.160, (p_min[j-1]+p_max[j-1])/2.0)
                          / PhaseSpaceFactor(1, 0.160, (p_min[j]+p_max[j])/2.0);
                f0AmpMax *= PhaseSpaceFactor(1, 0.160, (p_min[j-1]+p_max[j-1])/2.0)
                          / PhaseSpaceFactor(1, 0.160, (p_min[j]+p_max[j])/2.0);

                f2AmpMin *= PhaseSpaceFactor(1, 0.160, (p_min[j-1]+p_max[j-1])/2.0)
                          / PhaseSpaceFactor(1, 0.160, (p_min[j]+p_max[j])/2.0);
                f2AmpMax *= PhaseSpaceFactor(1, 0.160, (p_min[j-1]+p_max[j-1])/2.0)
                          / PhaseSpaceFactor(1, 0.160, (p_min[j]+p_max[j])/2.0);

                rhoAmpMin *= PhaseSpaceFactor(1, 0.160, (p_min[j-1]+p_max[j-1])/2.0)
                           / PhaseSpaceFactor(1, 0.160, (p_min[j]+p_max[j])/2.0);
                rhoAmpMax *= PhaseSpaceFactor(1, 0.160, (p_min[j-1]+p_max[j-1])/2.0)
                           / PhaseSpaceFactor(1, 0.160, (p_min[j]+p_max[j])/2.0);
            }

            fitBin[i][j][l]->SetParLimits(5,f0AmpMin,f0AmpMax);
            fitBin[i][j][l]->SetParLimits(8,f2AmpMin,f2AmpMax);
            fitBin[i][j][l]->SetParLimits(11,rhoAmpMin,rhoAmpMax);

			if( l!=0 ){
				fitBin[i][j][l]->SetParLimits(0, 0.5 * fabs(fitBin[i][j][0]->GetParameter(0)), 1.5 * fabs(fitBin[i][j][0]->GetParameter(0)));
                fitBin[i][j][l]->SetParLimits(5, 0.5 * fabs(fitBin[i][j][0]->GetParameter(5)), 1.5 * fabs(fitBin[i][j][0]->GetParameter(5)));
                fitBin[i][j][l]->SetParLimits(8, 0.5 * fabs(fitBin[i][j][0]->GetParameter(8)), 1.5 * fabs(fitBin[i][j][0]->GetParameter(8)));
                fitBin[i][j][l]->SetParLimits(11, 0.5 * fabs(fitBin[i][j][0]->GetParameter(11)), 1.5 * fabs(fitBin[i][j][0]->GetParameter(11)));
			}

            fresults[i][j][l] = (TFitResultPtr)hMassSub[i][j][l]->Fit(fitBin[i][j][l],"ERMS","",0.8,1.76);

            if( l==5 ){
                fitBin[i][j][l]->SetParLimits(0, 0.5 * fabs(fitBin[i][j][5]->GetParameter(0)), 1.5 * fabs(fitBin[i][j][5]->GetParameter(0)));
                fitBin[i][j][l]->SetParLimits(5, 0.5 * fabs(fitBin[i][j][5]->GetParameter(5)), 1.5 * fabs(fitBin[i][j][5]->GetParameter(5)));
                fitBin[i][j][l]->SetParLimits(8, 0.5 * fabs(fitBin[i][j][5]->GetParameter(8)), 1.5 * fabs(fitBin[i][j][5]->GetParameter(8)));
                fitBin[i][j][l]->SetParLimits(11, 0.5 * fabs(fitBin[i][j][5]->GetParameter(11)), 1.5 * fabs(fitBin[i][j][5]->GetParameter(11)));
				fresults[i][j][0] = (TFitResultPtr)hMassSub[i][j][0]->Fit(fitBin[i][j][0],"ERMS","",0.8,1.76);
            }

            for(int k=0;k<4;k++){
                for(int p=0;p<15;p++){
                    fitBinComp[i][j][l][k]->SetParameter(
                        p,
                        fitBin[i][j][l]->GetParameter(p)
                    );
                }

                for(int p=0;p<4;p++){
                    if(k==p) continue;
                    fitBinComp[i][j][l][k]->SetParameter(MagIndex[p],0);
                }
            }

            c->cd();

            hMassSub[i][j][l]->GetXaxis()->SetRangeUser(0.8,1.85);
            hMassSub[i][j][l]->GetXaxis()->SetTitle("#it{M}_{#pi#pi} (GeV/#it{c}^{2})");
            hMassSub[i][j][l]->GetYaxis()->SetTitle(
                Form("Counts / %.1lf MeV",hMassSub[i][j][l]->GetBinWidth(1)*1e3)
            );
            hMassSub[i][j][l]->SetTitle("");

            hMassSub[i][j][l]->GetXaxis()->SetTitleFont(43);
            hMassSub[i][j][l]->GetXaxis()->SetLabelFont(43);
            hMassSub[i][j][l]->GetYaxis()->SetTitleFont(43);
            hMassSub[i][j][l]->GetYaxis()->SetLabelFont(43);

            hMassSub[i][j][l]->GetXaxis()->SetTitleSize(32);
            hMassSub[i][j][l]->GetYaxis()->SetTitleSize(32);
            hMassSub[i][j][l]->GetXaxis()->SetLabelSize(28);
            hMassSub[i][j][l]->GetYaxis()->SetLabelSize(28);

            hMassSub[i][j][l]->SetMarkerStyle(24);
            hMassSub[i][j][l]->SetMarkerColor(1);
            hMassSub[i][j][l]->SetLineColor(1);

            hMassSub[i][j][l]->GetFunction(Form("f1_%d_%d_%d",i,j,l))->SetLineColor(kBlue);

            hMassSub[i][j][l]->SetMinimum(0);
            hMassSub[i][j][l]->Draw();

            for(int k=0;k<4;k++){
                fitBinComp[i][j][l][k]->SetLineWidth(2.0);
                fitBinComp[i][j][l][k]->SetLineColor(lcolor[k]);
                fitBinComp[i][j][l][k]->Draw("same");
            }

            leg->Clear();

            leg->AddEntry((TObject*)0, "ALICE work in progress", "");
            leg->AddEntry((TObject*)0, "LHC25ae apass2", "");
            leg->AddEntry((TObject*)0, Form(" FT0C %.0lf#font[122]{-}%.0lf%%",m_min[i],m_max[i]), "");
            leg->AddEntry((TObject*)0, "OO 5.36 TeV, |#it{y}| < 0.5", "");
            leg->AddEntry((TObject*)0, Form("%.1lf < #it{p}_{T} < %.1lf GeV/#it{c}",p_min[j],p_max[j]), "");

            leg->AddEntry(fitBinComp[i][j][l][0], "Residual bkg.", "l");
            leg->AddEntry(fitBinComp[i][j][l][1], "f_{0}(980)", "l");
            leg->AddEntry(fitBinComp[i][j][l][3], "#rho(770)^{0}", "l");
            leg->AddEntry(fitBinComp[i][j][l][2], "f_{2}(1270)", "l");

            leg->Draw();

            c->SaveAs(Form("figs/fitout_%d_%d_%d.pdf",i,j,l));
        }
    }
 }

 double f0Yield[ncent][npt][nep];
 double f0YieldStat[ncent][npt][nep];

 double f0IntMin = 0.95;
 double f0IntMax = 1.03;

 int f0ParAll[3] = {4, 5, 6};   // f0 mass, amp, width
 TGraphErrors* gMod[ncent][npt];

 for(int i=0;i<ncent;i++){
    for(int j=0;j<npt;j++){
		gMod[i][j] = new TGraphErrors();
        for(int l=0;l<nep;l++){

            TF1* f0Func = new TF1(
                Form("f0Func_%d_%d_%d",i,j,l),
                sfit,
                0.7,
                1.8,
                15
            );

            for(int p=0;p<15;p++){
                f0Func->SetParameter(p, fitBin[i][j][l]->GetParameter(p));
            }

            f0Yield[i][j][l] = f0Func->Integral(f0IntMin, f0IntMax);
			f0YieldStat[i][j][l] = calculateError(fitBin[i][j][l]);

            cout << "i = " << i
                 << ", j = " << j
                 << ", l = " << l
                 << " : f0 yield = "
                 << f0Yield[i][j][l]
                 << " +/- "
                 << f0YieldStat[i][j][l]
                 << endl;

			cout << (f0Yield[i][j][l] / hMassSub[i][j][l]->GetBinWidth(1)) / nevt[i] << endl;

			gMod[i][j]->SetPoint(l, (0.5 + l) * TMath::Pi() / 3.0, f0Yield[i][j][l]);
			gMod[i][j]->SetPointError(l, TMath::Pi() / 6.0, f0YieldStat[i][j][l]);
        }
    }
 }
 TFile* fotu = new TFile("FitOut.root", "recreate");
 for(int i=0;i<ncent;i++){
    for(int j=0;j<npt;j++){
        for(int l=0;l<nep;l++){
			for(int k=0;k<4;k++){
				fitBinComp[i][j][l][k]->Write();
			}
			fitBin[i][j][l]->Write();
		}
		gMod[i][j]->SetName(Form("gMod_%d_%d",i,j));
		gMod[i][j]->Write();
	}
 }
}
