#ifdef __CLING__
#pragma cling optimize(0)
#endif
void p2_sigma_et_full_window_5x6()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:33:45 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-16,0.05184593,90.66667,4.386922);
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
   
   TProfile *p2_sigma_et_full_window_5x6 = new TProfile("p2_sigma_et_full_window_5x6","p2_sigma_et_full_window_5x6",9, xAxis   p2_sigma_et_full_window_5x6->SetBinEntries(1,43569);
   p2_sigma_et_full_window_5x6->SetBinEntries(2,55283);
   p2_sigma_et_full_window_5x6->SetBinEntries(3,110450);
   p2_sigma_et_full_window_5x6->SetBinEntries(4,110257);
   p2_sigma_et_full_window_5x6->SetBinEntries(5,110141);
   p2_sigma_et_full_window_5x6->SetBinEntries(6,109952);
   p2_sigma_et_full_window_5x6->SetBinEntries(7,110292);
   p2_sigma_et_full_window_5x6->SetBinEntries(8,110253);
   p2_sigma_et_full_window_5x6->SetBinEntries(9,110649);
   p2_sigma_et_full_window_5x6->SetBinEntries(10,154796);
   p2_sigma_et_full_window_5x6->SetBinContent(1,174409.9);
   p2_sigma_et_full_window_5x6->SetBinContent(2,206187.3);
   p2_sigma_et_full_window_5x6->SetBinContent(3,362809.4);
   p2_sigma_et_full_window_5x6->SetBinContent(4,300049.7);
   p2_sigma_et_full_window_5x6->SetBinContent(5,242349.2);
   p2_sigma_et_full_window_5x6->SetBinContent(6,191104.5);
   p2_sigma_et_full_window_5x6->SetBinContent(7,149562.7);
   p2_sigma_et_full_window_5x6->SetBinContent(8,117105.1);
   p2_sigma_et_full_window_5x6->SetBinContent(9,95136.91);
   p2_sigma_et_full_window_5x6->SetBinContent(10,112264.6);
   p2_sigma_et_full_window_5x6->SetBinError(1,839.8734);
   p2_sigma_et_full_window_5x6->SetBinError(2,882.1667);
   p2_sigma_et_full_window_5x6->SetBinError(3,1100.488);
   p2_sigma_et_full_window_5x6->SetBinError(4,912.767);
   p2_sigma_et_full_window_5x6->SetBinError(5,738.915);
   p2_sigma_et_full_window_5x6->SetBinError(6,584.1423);
   p2_sigma_et_full_window_5x6->SetBinError(7,457.1148);
   p2_sigma_et_full_window_5x6->SetBinError(8,358.0169);
   p2_sigma_et_full_window_5x6->SetBinError(9,289.7402);
   p2_sigma_et_full_window_5x6->SetBinError(10,287.7501);
   p2_sigma_et_full_window_5x6->SetEntries(1025642);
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
