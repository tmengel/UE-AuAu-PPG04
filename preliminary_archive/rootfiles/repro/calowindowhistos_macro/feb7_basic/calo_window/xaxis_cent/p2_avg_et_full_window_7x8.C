#ifdef __CLING__
#pragma cling optimize(0)
#endif
void p2_avg_et_full_window_7x8()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:44:31 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-16,-9.490004,90.66667,53.77669);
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
   
   TProfile *p2_avg_et_full_window_7x8 = new TProfile("p2_avg_et_full_window_7x8","p2_avg_et_full_window_7x8",9, xAxis   p2_avg_et_full_window_7x8->SetBinEntries(1,41515);
   p2_avg_et_full_window_7x8->SetBinEntries(2,53489);
   p2_avg_et_full_window_7x8->SetBinEntries(3,108849);
   p2_avg_et_full_window_7x8->SetBinEntries(4,110276);
   p2_avg_et_full_window_7x8->SetBinEntries(5,110721);
   p2_avg_et_full_window_7x8->SetBinEntries(6,110995);
   p2_avg_et_full_window_7x8->SetBinEntries(7,111325);
   p2_avg_et_full_window_7x8->SetBinEntries(8,111428);
   p2_avg_et_full_window_7x8->SetBinEntries(9,111906);
   p2_avg_et_full_window_7x8->SetBinEntries(10,156604);
   p2_avg_et_full_window_7x8->SetBinContent(1,2000265);
   p2_avg_et_full_window_7x8->SetBinContent(2,2178582);
   p2_avg_et_full_window_7x8->SetBinContent(3,3325528);
   p2_avg_et_full_window_7x8->SetBinContent(4,2278872);
   p2_avg_et_full_window_7x8->SetBinContent(5,1502661);
   p2_avg_et_full_window_7x8->SetBinContent(6,937003.7);
   p2_avg_et_full_window_7x8->SetBinContent(7,543580.9);
   p2_avg_et_full_window_7x8->SetBinContent(8,285690.5);
   p2_avg_et_full_window_7x8->SetBinContent(9,133796.8);
   p2_avg_et_full_window_7x8->SetBinContent(10,62489.08);
   p2_avg_et_full_window_7x8->SetBinError(1,9857.432);
   p2_avg_et_full_window_7x8->SetBinError(2,9479.991);
   p2_avg_et_full_window_7x8->SetBinError(3,10203.29);
   p2_avg_et_full_window_7x8->SetBinError(4,6969.956);
   p2_avg_et_full_window_7x8->SetBinError(5,4612.097);
   p2_avg_et_full_window_7x8->SetBinError(6,2897.124);
   p2_avg_et_full_window_7x8->SetBinError(7,1704.11);
   p2_avg_et_full_window_7x8->SetBinError(8,919.4602);
   p2_avg_et_full_window_7x8->SetBinError(9,455.6663);
   p2_avg_et_full_window_7x8->SetBinError(10,224.9682);
   p2_avg_et_full_window_7x8->SetEntries(1027108);
   p2_avg_et_full_window_7x8->SetStats(0);
   p2_avg_et_full_window_7x8->SetLineWidth(2);
   p2_avg_et_full_window_7x8->SetMarkerStyle(20);
   p2_avg_et_full_window_7x8->SetMarkerSize(1.2);
   p2_avg_et_full_window_7x8->GetXaxis()->SetTitle("Centrality [%]");
   p2_avg_et_full_window_7x8->GetXaxis()->SetNdivisions(505);
   p2_avg_et_full_window_7x8->GetXaxis()->SetLabelFont(42);
   p2_avg_et_full_window_7x8->GetXaxis()->SetLabelSize(0.05);
   p2_avg_et_full_window_7x8->GetXaxis()->SetTitleSize(0.05);
   p2_avg_et_full_window_7x8->GetXaxis()->SetTitleOffset(1.4);
   p2_avg_et_full_window_7x8->GetXaxis()->SetTitleFont(42);
   p2_avg_et_full_window_7x8->GetYaxis()->SetTitle("#bar{#LT E_{T}^{7x8} #GT} [GeV]");
   p2_avg_et_full_window_7x8->GetYaxis()->SetNdivisions(505);
   p2_avg_et_full_window_7x8->GetYaxis()->SetLabelFont(42);
   p2_avg_et_full_window_7x8->GetYaxis()->SetLabelSize(0.05);
   p2_avg_et_full_window_7x8->GetYaxis()->SetTitleSize(0.05);
   p2_avg_et_full_window_7x8->GetYaxis()->SetTitleOffset(1.4);
   p2_avg_et_full_window_7x8->GetYaxis()->SetTitleFont(42);
   p2_avg_et_full_window_7x8->GetZaxis()->SetLabelFont(42);
   p2_avg_et_full_window_7x8->GetZaxis()->SetLabelSize(0.05);
   p2_avg_et_full_window_7x8->GetZaxis()->SetTitleSize(0.05);
   p2_avg_et_full_window_7x8->GetZaxis()->SetTitleOffset(1);
   p2_avg_et_full_window_7x8->GetZaxis()->SetTitleFont(42);
   p2_avg_et_full_window_7x8->Draw("");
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
