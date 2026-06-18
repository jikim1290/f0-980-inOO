{
 TFile* fin = new TFile("data/AnalysisResults_OO.root","read");

 THnSparse* hInvMassUS = (THnSparse*)fin->Get("f0980pbpbanalysis/hInvMass_f0980_US_EPA");
 THnSparse* hInvMassLSpp = (THnSparse*)fin->Get("f0980pbpbanalysis/hInvMass_f0980_LSpp_EPA");
 THnSparse* hInvMassLSmm = (THnSparse*)fin->Get("f0980pbpbanalysis/hInvMass_f0980_LSmm_EPA");

/*
 THnSparse* hInvMassUS = (THnSparse*)fin->Get("lf-f0980analysis/hInvMass_f0980_US");
 THnSparse* hInvMassLSpp = (THnSparse*)fin->Get("lf-f0980analysis/hInvMass_f0980_LSpp");
 THnSparse* hInvMassLSmm = (THnSparse*)fin->Get("lf-f0980analysis/hInvMass_f0980_LSmm");
*/
 const int nmult = 5;
 const int npt = 5;

 double m_min[nmult] = {
	 0, 10, 30, 50, 10
 };
 double m_max[nmult] = {
	10, 30, 50, 80, 80
 };

 double p_min[npt] = {
    0.0, 1.0, 2.0, 3.0, 5.0
 };
 double p_max[npt] = {
    1.0, 2.0, 3.0, 5.0, 10.0
 };


 TH1D* hMassUS[nmult][npt];
 TH1D* hMasspp[nmult][npt];
 TH1D* hMassmm[nmult][npt];
 TH1D* hMassppmm[nmult][npt];
 TH1D* hMassLS[nmult][npt];

 TH1D* hMassSub[nmult][npt];
 TH1D* hMassRatio[nmult][npt];

 TCanvas* c = new TCanvas("c","c",800,600);
 gStyle->SetOptStat(0);
 gPad->SetLeftMargin(0.13);
 gPad->SetBottomMargin(0.13);
 gPad->SetTopMargin(0.05);
 gPad->SetRightMargin(0.05);

 TLegend* leg = new TLegend(0.5,0.6,0.9,0.9);
 leg->SetTextFont(43);
 leg->SetTextSize(28);
 leg->SetFillStyle(0);
 leg->SetLineWidth(0);


// hInvMassUS->GetAxis(3)->SetRangeUser(2.1, 3.9);
// hInvMassLSpp->GetAxis(3)->SetRangeUser(2.1, 3.9);
// hInvMassLSmm->GetAxis(3)->SetRangeUser(2.1, 3.9);

 double scaling;

 for(int i=0;i<nmult;i++){
	hInvMassUS->GetAxis(2)->SetRangeUser(m_min[i], m_max[i]-0.001);
    hInvMassLSpp->GetAxis(2)->SetRangeUser(m_min[i], m_max[i]-0.001);
    hInvMassLSmm->GetAxis(2)->SetRangeUser(m_min[i], m_max[i]-0.001);

	for(int j=0;j<npt;j++){
		hInvMassUS->GetAxis(1)->SetRangeUser(p_min[j], p_max[j]-0.001);
        hInvMassLSpp->GetAxis(1)->SetRangeUser(p_min[j], p_max[j]-0.001);
        hInvMassLSmm->GetAxis(1)->SetRangeUser(p_min[j], p_max[j]-0.001);

		hMassUS[i][j] = (TH1D*)hInvMassUS->Projection(0);
		hMassUS[i][j]->SetName(Form("hMassUS_%d_%d",i,j));
		hMasspp[i][j] = (TH1D*)hInvMassLSpp->Projection(0);
		hMasspp[i][j]->SetName(Form("hMasspp_%d_%d",i,j));
		hMassmm[i][j] = (TH1D*)hInvMassLSmm->Projection(0);
		hMassmm[i][j]->SetName(Form("hMassmm_%d_%d",i,j));

		hMassppmm[i][j] = (TH1D*)hMasspp[i][j]->Clone(Form("hMassppmm_%d_%d",i,j));
		hMassppmm[i][j]->Divide( hMassmm[i][j] );

		hMassLS[i][j] = (TH1D*)hMasspp[i][j]->Clone(Form("hInvMass_LS_%d_%d",i,j));
		for(int k=0;k<hMassLS[i][j]->GetNbinsX();k++){
			hMassLS[i][j]->SetBinContent( k+1, 2.0*sqrt( hMasspp[i][j]->GetBinContent(k+1) * hMassmm[i][j]->GetBinContent(k+1) ) );
			hMassLS[i][j]->SetBinError( k+1, sqrt( hMasspp[i][j]->GetBinContent(k+1) * hMassmm[i][j]->GetBinContent(k+1) ) * sqrt(
				pow( hMasspp[i][j]->GetBinError(k+1) / hMasspp[i][j]->GetBinContent(k+1),2 ) +
				pow( hMassmm[i][j]->GetBinError(k+1) / hMassmm[i][j]->GetBinContent(k+1),2 ) ) );
		}
		hMassRatio[i][j] = (TH1D*)hMassUS[i][j]->Clone(Form("hMassRatio_%d_%d",i,j));
		hMassRatio[i][j]->Divide( hMassLS[i][j] );

//		scaling = hMassUS[i][j]->Integral( hMassUS[i][j]->GetXaxis()->FindBin(1.6), hMassUS[i][j]->GetXaxis()->FindBin(1.8 - 1e-5 ) );
//		scaling /= hMassLS[i][j]->Integral( hMassUS[i][j]->GetXaxis()->FindBin(1.6), hMassUS[i][j]->GetXaxis()->FindBin(1.8 - 1e-5 ) );
		hMassSub[i][j] = (TH1D*)hMassUS[i][j]->Clone(Form("hInvMass_sub_%d_%d",i,j));
		hMassSub[i][j]->Add( hMassLS[i][j], -1.0 );
//		cout << scaling << endl;
//		hMassSub[i][j]->Rebin(5);

//		hMassSub[i][j]->GetXaxis()->SetRangeUser(0.985,1.07);
		hMassSub[i][j]->SetTitle(";#it{M}_{KK} (GeV/#it{c}^{2});#Counts");
		hMassSub[i][j]->Draw();
		leg->Clear();
		leg->AddEntry( (TObject*)0, Form("pp 13.6 TeV, %.0lf#font[122]{-}%.0lf%%",m_min[i],m_max[i]), "");
		leg->AddEntry( (TObject*)0, Form("%.1lf < #it{p}_{T} < %.1lf GeV/#it{c}",p_min[j],p_max[j]), "");
		leg->AddEntry( hMassSub[i][j], "Like-sign subtracted", "p");
		leg->Draw();

		c->SaveAs(Form("figs/InvMass_%d_%d.pdf",i,j));		

		hMassRatio[i][j]->Draw();
		c->SaveAs(Form("figs/InvMassRatio_%d_%d.pdf",i,j));
	}
 }

 TFile* fout = new TFile("LS_sub_Out.root","recreate");
 for(int i=0;i<nmult;i++){
    for(int j=0;j<npt;j++){
		hMassSub[i][j]->Rebin(5);
        hMassSub[i][j]->Write();
		hMassppmm[i][j]->Write();
    }
 }


}

