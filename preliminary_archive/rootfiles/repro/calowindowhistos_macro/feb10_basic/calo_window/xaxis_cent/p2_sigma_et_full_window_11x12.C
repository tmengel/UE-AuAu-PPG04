#ifdef __CLING__
#pragma cling optimize(0)
#endif
void p2_sigma_et_full_window_11x12()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:33:46 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-16,-0.06074456,90.66667,9.7814);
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
   
   TProfile *p2_sigma_et_full_window_11x12 = new TProfile("p2_sigma_et_full_window_11x12","p2_sigma_et_full_window_11x12",9, xAxis   p2_sigma_et_full_window_11x12->SetBinEntries(1,43569);
   p2_sigma_et_full_window_11x12->SetBinEntries(2,55283);
   p2_sigma_et_full_window_11x12->SetBinEntries(3,110450);
   p2_sigma_et_full_window_11x12->SetBinEntries(4,110257);
   p2_sigma_et_full_window_11x12->SetBinEntries(5,110141);
   p2_sigma_et_full_window_11x12->SetBinEntries(6,109952);
   p2_sigma_et_full_window_11x12->SetBinEntries(7,110292);
   p2_sigma_et_full_window_11x12->SetBinEntries(8,110253);
   p2_sigma_et_full_window_11x12->SetBinEntries(9,110649);
   p2_sigma_et_full_window_11x12->SetBinEntries(10,154796);
   p2_sigma_et_full_window_11x12->SetBinContent(1,388013.5);
   p2_sigma_et_full_window_11x12->SetBinContent(2,466299.6);
   p2_sigma_et_full_window_11x12->SetBinContent(3,837726.1);
   p2_sigma_et_full_window_11x12->SetBinContent(4,695825.5);
   p2_sigma_et_full_window_11x12->SetBinContent(5,552135.7);
   p2_sigma_et_full_window_11x12->SetBinContent(6,423311.7);
   p2_sigma_et_full_window_11x12->SetBinContent(7,321491.3);
   p2_sigma_et_full_window_11x12->SetBinContent(8,245796.3);
   p2_sigma_et_full_window_11x12->SetBinContent(9,196286.6);
   p2_sigma_et_full_window_11x12->SetBinContent(10,229092.5);
   p2_sigma_et_full_window_11x12->SetBinError(1,1896.557);
   p2_sigma_et_full_window_11x12->SetBinError(2,2026.773);
   p2_sigma_et_full_window_11x12->SetBinError(3,2584.356);
   p2_sigma_et_full_window_11x12->SetBinError(4,2156.194);
   p2_sigma_et_full_window_11x12->SetBinError(5,1715.809);
   p2_sigma_et_full_window_11x12->SetBinError(6,1318.381);
   p2_sigma_et_full_window_11x12->SetBinError(7,1000.27);
   p2_sigma_et_full_window_11x12->SetBinError(8,764.1264);
   p2_sigma_et_full_window_11x12->SetBinError(9,607.2552);
   p2_sigma_et_full_window_11x12->SetBinError(10,595.9574);
   p2_sigma_et_full_window_11x12->SetEntries(1025642);
   p2_sigma_et_full_window_11x12->SetStats(0);
   p2_sigma_et_full_window_11x12->SetLineWidth(2);
   p2_sigma_et_full_window_11x12->SetMarkerStyle(20);
   p2_sigma_et_full_window_11x12->SetMarkerSize(1.2);
   p2_sigma_et_full_window_11x12->GetXaxis()->SetTitle("Centrality [%]");
   p2_sigma_et_full_window_11x12->GetXaxis()->SetNdivisions(505);
   p2_sigma_et_full_window_11x12->GetXaxis()->SetLabelFont(42);
   p2_sigma_et_full_window_11x12->GetXaxis()->SetLabelSize(0.05);
   p2_sigma_et_full_window_11x12->GetXaxis()->SetTitleSize(0.05);
   p2_sigma_et_full_window_11x12->GetXaxis()->SetTitleOffset(1.4);
   p2_sigma_et_full_window_11x12->GetXaxis()->SetTitleFont(42);
   p2_sigma_et_full_window_11x12->GetYaxis()->SetTitle("#bar{#sigma}^{11x12} [GeV]");
   p2_sigma_et_full_window_11x12->GetYaxis()->SetNdivisions(505);
   p2_sigma_et_full_window_11x12->GetYaxis()->SetLabelFont(42);
   p2_sigma_et_full_window_11x12->GetYaxis()->SetLabelSize(0.05);
   p2_sigma_et_full_window_11x12->GetYaxis()->SetTitleSize(0.05);
   p2_sigma_et_full_window_11x12->GetYaxis()->SetTitleOffset(1.4);
   p2_sigma_et_full_window_11x12->GetYaxis()->SetTitleFont(42);
   p2_sigma_et_full_window_11x12->GetZaxis()->SetLabelFont(42);
   p2_sigma_et_full_window_11x12->GetZaxis()->SetLabelSize(0.05);
   p2_sigma_et_full_window_11x12->GetZaxis()->SetTitleSize(0.05);
   p2_sigma_et_full_window_11x12->GetZaxis()->SetTitleOffset(1);
   p2_sigma_et_full_window_11x12->GetZaxis()->SetTitleFont(42);
   p2_sigma_et_full_window_11x12->Draw("");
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
      tex = new TLatex(0.45,0.75,"11x12 Towers");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
