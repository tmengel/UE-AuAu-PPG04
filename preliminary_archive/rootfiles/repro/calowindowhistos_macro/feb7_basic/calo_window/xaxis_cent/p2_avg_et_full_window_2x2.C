#ifdef __CLING__
#pragma cling optimize(0)
#endif
void p2_avg_et_full_window_2x2()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:44:30 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-16,-0.6871582,90.66667,3.893896);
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
   
   TProfile *p2_avg_et_full_window_2x2 = new TProfile("p2_avg_et_full_window_2x2","p2_avg_et_full_window_2x2",9, xAxis   p2_avg_et_full_window_2x2->SetBinEntries(1,41515);
   p2_avg_et_full_window_2x2->SetBinEntries(2,53489);
   p2_avg_et_full_window_2x2->SetBinEntries(3,108849);
   p2_avg_et_full_window_2x2->SetBinEntries(4,110276);
   p2_avg_et_full_window_2x2->SetBinEntries(5,110721);
   p2_avg_et_full_window_2x2->SetBinEntries(6,110995);
   p2_avg_et_full_window_2x2->SetBinEntries(7,111325);
   p2_avg_et_full_window_2x2->SetBinEntries(8,111428);
   p2_avg_et_full_window_2x2->SetBinEntries(9,111906);
   p2_avg_et_full_window_2x2->SetBinEntries(10,156604);
   p2_avg_et_full_window_2x2->SetBinContent(1,144838);
   p2_avg_et_full_window_2x2->SetBinContent(2,157829.2);
   p2_avg_et_full_window_2x2->SetBinContent(3,241129.6);
   p2_avg_et_full_window_2x2->SetBinContent(4,165435.2);
   p2_avg_et_full_window_2x2->SetBinContent(5,109234.1);
   p2_avg_et_full_window_2x2->SetBinContent(6,68224);
   p2_avg_et_full_window_2x2->SetBinContent(7,39640.86);
   p2_avg_et_full_window_2x2->SetBinContent(8,20876.45);
   p2_avg_et_full_window_2x2->SetBinContent(9,9800.519);
   p2_avg_et_full_window_2x2->SetBinContent(10,4591.219);
   p2_avg_et_full_window_2x2->SetBinError(1,713.6359);
   p2_avg_et_full_window_2x2->SetBinError(2,686.6053);
   p2_avg_et_full_window_2x2->SetBinError(3,739.5653);
   p2_avg_et_full_window_2x2->SetBinError(4,505.7189);
   p2_avg_et_full_window_2x2->SetBinError(5,335.0044);
   p2_avg_et_full_window_2x2->SetBinError(6,210.673);
   p2_avg_et_full_window_2x2->SetBinError(7,124.0042);
   p2_avg_et_full_window_2x2->SetBinError(8,66.91343);
   p2_avg_et_full_window_2x2->SetBinError(9,33.06246);
   p2_avg_et_full_window_2x2->SetBinError(10,16.00096);
   p2_avg_et_full_window_2x2->SetEntries(1027108);
   p2_avg_et_full_window_2x2->SetStats(0);
   p2_avg_et_full_window_2x2->SetLineWidth(2);
   p2_avg_et_full_window_2x2->SetMarkerStyle(20);
   p2_avg_et_full_window_2x2->SetMarkerSize(1.2);
   p2_avg_et_full_window_2x2->GetXaxis()->SetTitle("Centrality [%]");
   p2_avg_et_full_window_2x2->GetXaxis()->SetNdivisions(505);
   p2_avg_et_full_window_2x2->GetXaxis()->SetLabelFont(42);
   p2_avg_et_full_window_2x2->GetXaxis()->SetLabelSize(0.05);
   p2_avg_et_full_window_2x2->GetXaxis()->SetTitleSize(0.05);
   p2_avg_et_full_window_2x2->GetXaxis()->SetTitleOffset(1.4);
   p2_avg_et_full_window_2x2->GetXaxis()->SetTitleFont(42);
   p2_avg_et_full_window_2x2->GetYaxis()->SetTitle("#bar{#LT E_{T}^{2x2} #GT} [GeV]");
   p2_avg_et_full_window_2x2->GetYaxis()->SetNdivisions(505);
   p2_avg_et_full_window_2x2->GetYaxis()->SetLabelFont(42);
   p2_avg_et_full_window_2x2->GetYaxis()->SetLabelSize(0.05);
   p2_avg_et_full_window_2x2->GetYaxis()->SetTitleSize(0.05);
   p2_avg_et_full_window_2x2->GetYaxis()->SetTitleOffset(1.4);
   p2_avg_et_full_window_2x2->GetYaxis()->SetTitleFont(42);
   p2_avg_et_full_window_2x2->GetZaxis()->SetLabelFont(42);
   p2_avg_et_full_window_2x2->GetZaxis()->SetLabelSize(0.05);
   p2_avg_et_full_window_2x2->GetZaxis()->SetTitleSize(0.05);
   p2_avg_et_full_window_2x2->GetZaxis()->SetTitleOffset(1);
   p2_avg_et_full_window_2x2->GetZaxis()->SetTitleFont(42);
   p2_avg_et_full_window_2x2->Draw("");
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
      tex = new TLatex(0.45,0.75,"2x2 Towers");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
