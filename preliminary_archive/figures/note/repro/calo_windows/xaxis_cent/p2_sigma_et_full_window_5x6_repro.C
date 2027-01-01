#ifdef __CLING__
#pragma cling optimize(0)
#endif
void p2_sigma_et_full_window_5x6()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:44:31 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-16,0.05233147,90.66667,4.384814);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   c->SetFrameBorderMode(0);
   Double_t xAxis[10] = {0, 5, 10, 20, 30, 40, 50, 60, 70, 80}; 
   
   TProfile *p2_sigma_et_full_window_5x6 = new TProfile("p2_sigma_et_full_window_5x6","p2_sigma_et_full_window_5x6",9, xAxis   p2_sigma_et_full_window_5x6->SetBinEntries(1,41515);
   p2_sigma_et_full_window_5x6->SetBinEntries(2,53489);
   p2_sigma_et_full_window_5x6->SetBinEntries(3,108849);
   p2_sigma_et_full_window_5x6->SetBinEntries(4,110276);
   p2_sigma_et_full_window_5x6->SetBinEntries(5,110721);
   p2_sigma_et_full_window_5x6->SetBinEntries(6,110995);
   p2_sigma_et_full_window_5x6->SetBinEntries(7,111325);
   p2_sigma_et_full_window_5x6->SetBinEntries(8,111428);
   p2_sigma_et_full_window_5x6->SetBinEntries(9,111906);
   p2_sigma_et_full_window_5x6->SetBinEntries(10,156604);
   p2_sigma_et_full_window_5x6->SetBinContent(1,166107.7);
   p2_sigma_et_full_window_5x6->SetBinContent(2,199370.2);
   p2_sigma_et_full_window_5x6->SetBinContent(3,357319.7);
   p2_sigma_et_full_window_5x6->SetBinContent(4,300000.9);
   p2_sigma_et_full_window_5x6->SetBinContent(5,243562);
   p2_sigma_et_full_window_5x6->SetBinContent(6,192891.3);
   p2_sigma_et_full_window_5x6->SetBinContent(7,150955.9);
   p2_sigma_et_full_window_5x6->SetBinContent(8,118356.3);
   p2_sigma_et_full_window_5x6->SetBinContent(9,96217.69);
   p2_sigma_et_full_window_5x6->SetBinContent(10,113574.5);
   p2_sigma_et_full_window_5x6->SetBinError(1,819.4408);
   p2_sigma_et_full_window_5x6->SetBinError(2,867.1722);
   p2_sigma_et_full_window_5x6->SetBinError(3,1091.78);
   p2_sigma_et_full_window_5x6->SetBinError(4,912.5352);
   p2_sigma_et_full_window_5x6->SetBinError(5,740.6679);
   p2_sigma_et_full_window_5x6->SetBinError(6,586.8215);
   p2_sigma_et_full_window_5x6->SetBinError(7,459.2271);
   p2_sigma_et_full_window_5x6->SetBinError(8,359.9272);
   p2_sigma_et_full_window_5x6->SetBinError(9,291.3804);
   p2_sigma_et_full_window_5x6->SetBinError(10,289.4211);
   p2_sigma_et_full_window_5x6->SetEntries(1027108);
   p2_sigma_et_full_window_5x6->SetStats(0);
   p2_sigma_et_full_window_5x6->SetLineWidth(2);
   p2_sigma_et_full_window_5x6->SetMarkerStyle(20);
   p2_sigma_et_full_window_5x6->SetMarkerSize(1.2);
   p2_sigma_et_full_window_5x6->GetXaxis()->SetTitle("Centrality [%]");
   p2_sigma_et_full_window_5x6->GetXaxis()->SetNdivisions(505);
   p2_sigma_et_full_window_5x6->GetXaxis()->SetLabelFont(42);
   p2_sigma_et_full_window_5x6->GetXaxis()->SetLabelSize(0.05);
   p2_sigma_et_full_window_5x6->GetXaxis()->SetTitleSize(0.05);
   p2_sigma_et_full_window_5x6->GetXaxis()->SetTitleOffset(1.4);
   p2_sigma_et_full_window_5x6->GetXaxis()->SetTitleFont(42);
   p2_sigma_et_full_window_5x6->GetYaxis()->SetTitle("#bar{#sigma}^{5x6} [GeV]");
   p2_sigma_et_full_window_5x6->GetYaxis()->SetNdivisions(505);
   p2_sigma_et_full_window_5x6->GetYaxis()->SetLabelFont(42);
   p2_sigma_et_full_window_5x6->GetYaxis()->SetLabelSize(0.05);
   p2_sigma_et_full_window_5x6->GetYaxis()->SetTitleSize(0.05);
   p2_sigma_et_full_window_5x6->GetYaxis()->SetTitleOffset(1.4);
   p2_sigma_et_full_window_5x6->GetYaxis()->SetTitleFont(42);
   p2_sigma_et_full_window_5x6->GetZaxis()->SetLabelFont(42);
   p2_sigma_et_full_window_5x6->GetZaxis()->SetLabelSize(0.05);
   p2_sigma_et_full_window_5x6->GetZaxis()->SetTitleSize(0.05);
   p2_sigma_et_full_window_5x6->GetZaxis()->SetTitleOffset(1);
   p2_sigma_et_full_window_5x6->GetZaxis()->SetTitleFont(42);
   p2_sigma_et_full_window_5x6->Draw("");
   TLatex *   tex = new TLatex(0.45,0.85,"#it{#bf{sPHENIX}} Internal");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.45,0.8,"2024 Au+Au 200 GeV");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.45,0.75,"5x6 Towers");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
