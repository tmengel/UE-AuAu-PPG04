#ifdef __CLING__
#pragma cling optimize(0)
#endif
void p2_sigma_et_full_window_7x8()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:44:31 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-16,0.02626494,90.66667,6.249768);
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
   
   TProfile *p2_sigma_et_full_window_7x8 = new TProfile("p2_sigma_et_full_window_7x8","p2_sigma_et_full_window_7x8",9, xAxis   p2_sigma_et_full_window_7x8->SetBinEntries(1,41515);
   p2_sigma_et_full_window_7x8->SetBinEntries(2,53489);
   p2_sigma_et_full_window_7x8->SetBinEntries(3,108849);
   p2_sigma_et_full_window_7x8->SetBinEntries(4,110276);
   p2_sigma_et_full_window_7x8->SetBinEntries(5,110721);
   p2_sigma_et_full_window_7x8->SetBinEntries(6,110995);
   p2_sigma_et_full_window_7x8->SetBinEntries(7,111325);
   p2_sigma_et_full_window_7x8->SetBinEntries(8,111428);
   p2_sigma_et_full_window_7x8->SetBinEntries(9,111906);
   p2_sigma_et_full_window_7x8->SetBinEntries(10,156604);
   p2_sigma_et_full_window_7x8->SetBinContent(1,236542);
   p2_sigma_et_full_window_7x8->SetBinContent(2,285568.2);
   p2_sigma_et_full_window_7x8->SetBinContent(3,515716.9);
   p2_sigma_et_full_window_7x8->SetBinContent(4,433469.1);
   p2_sigma_et_full_window_7x8->SetBinContent(5,349502.9);
   p2_sigma_et_full_window_7x8->SetBinContent(6,273740);
   p2_sigma_et_full_window_7x8->SetBinContent(7,211816.8);
   p2_sigma_et_full_window_7x8->SetBinContent(8,164479.6);
   p2_sigma_et_full_window_7x8->SetBinContent(9,132748.4);
   p2_sigma_et_full_window_7x8->SetBinContent(10,155863.1);
   p2_sigma_et_full_window_7x8->SetBinError(1,1171.376);
   p2_sigma_et_full_window_7x8->SetBinError(2,1247.182);
   p2_sigma_et_full_window_7x8->SetBinError(3,1582.939);
   p2_sigma_et_full_window_7x8->SetBinError(4,1325.305);
   p2_sigma_et_full_window_7x8->SetBinError(5,1068.5);
   p2_sigma_et_full_window_7x8->SetBinError(6,837.1129);
   p2_sigma_et_full_window_7x8->SetBinError(7,647.5037);
   p2_sigma_et_full_window_7x8->SetBinError(8,502.446);
   p2_sigma_et_full_window_7x8->SetBinError(9,403.6942);
   p2_sigma_et_full_window_7x8->SetBinError(10,398.6514);
   p2_sigma_et_full_window_7x8->SetEntries(1027108);
   p2_sigma_et_full_window_7x8->SetStats(0);
   p2_sigma_et_full_window_7x8->SetLineWidth(2);
   p2_sigma_et_full_window_7x8->SetMarkerStyle(20);
   p2_sigma_et_full_window_7x8->SetMarkerSize(1.2);
   p2_sigma_et_full_window_7x8->GetXaxis()->SetTitle("Centrality [%]");
   p2_sigma_et_full_window_7x8->GetXaxis()->SetNdivisions(505);
   p2_sigma_et_full_window_7x8->GetXaxis()->SetLabelFont(42);
   p2_sigma_et_full_window_7x8->GetXaxis()->SetLabelSize(0.05);
   p2_sigma_et_full_window_7x8->GetXaxis()->SetTitleSize(0.05);
   p2_sigma_et_full_window_7x8->GetXaxis()->SetTitleOffset(1.4);
   p2_sigma_et_full_window_7x8->GetXaxis()->SetTitleFont(42);
   p2_sigma_et_full_window_7x8->GetYaxis()->SetTitle("#bar{#sigma}^{7x8} [GeV]");
   p2_sigma_et_full_window_7x8->GetYaxis()->SetNdivisions(505);
   p2_sigma_et_full_window_7x8->GetYaxis()->SetLabelFont(42);
   p2_sigma_et_full_window_7x8->GetYaxis()->SetLabelSize(0.05);
   p2_sigma_et_full_window_7x8->GetYaxis()->SetTitleSize(0.05);
   p2_sigma_et_full_window_7x8->GetYaxis()->SetTitleOffset(1.4);
   p2_sigma_et_full_window_7x8->GetYaxis()->SetTitleFont(42);
   p2_sigma_et_full_window_7x8->GetZaxis()->SetLabelFont(42);
   p2_sigma_et_full_window_7x8->GetZaxis()->SetLabelSize(0.05);
   p2_sigma_et_full_window_7x8->GetZaxis()->SetTitleSize(0.05);
   p2_sigma_et_full_window_7x8->GetZaxis()->SetTitleOffset(1);
   p2_sigma_et_full_window_7x8->GetZaxis()->SetTitleFont(42);
   p2_sigma_et_full_window_7x8->Draw("");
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
      tex = new TLatex(0.45,0.75,"7x8 Towers");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
