#ifdef __CLING__
#pragma cling optimize(0)
#endif
void p2_avg_et_full_window_9x10()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:33:46 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-16,-15.23073,90.66667,86.30747);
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
   
   TProfile *p2_avg_et_full_window_9x10 = new TProfile("p2_avg_et_full_window_9x10","p2_avg_et_full_window_9x10",9, xAxis   p2_avg_et_full_window_9x10->SetBinEntries(1,43569);
   p2_avg_et_full_window_9x10->SetBinEntries(2,55283);
   p2_avg_et_full_window_9x10->SetBinEntries(3,110450);
   p2_avg_et_full_window_9x10->SetBinEntries(4,110257);
   p2_avg_et_full_window_9x10->SetBinEntries(5,110141);
   p2_avg_et_full_window_9x10->SetBinEntries(6,109952);
   p2_avg_et_full_window_9x10->SetBinEntries(7,110292);
   p2_avg_et_full_window_9x10->SetBinEntries(8,110253);
   p2_avg_et_full_window_9x10->SetBinEntries(9,110649);
   p2_avg_et_full_window_9x10->SetBinEntries(10,154796);
   p2_avg_et_full_window_9x10->SetBinContent(1,3369127);
   p2_avg_et_full_window_9x10->SetBinContent(2,3614272);
   p2_avg_et_full_window_9x10->SetBinContent(3,5416687);
   p2_avg_et_full_window_9x10->SetBinContent(4,3654318);
   p2_avg_et_full_window_9x10->SetBinContent(5,2396392);
   p2_avg_et_full_window_9x10->SetBinContent(6,1487243);
   p2_avg_et_full_window_9x10->SetBinContent(7,862598.8);
   p2_avg_et_full_window_9x10->SetBinContent(8,452526.6);
   p2_avg_et_full_window_9x10->SetBinContent(9,211656.8);
   p2_avg_et_full_window_9x10->SetBinContent(10,98800.63);
   p2_avg_et_full_window_9x10->SetBinError(1,16208.33);
   p2_avg_et_full_window_9x10->SetBinError(2,15471.69);
   p2_avg_et_full_window_9x10->SetBinError(3,16500.5);
   p2_avg_et_full_window_9x10->SetBinError(4,11179.85);
   p2_avg_et_full_window_9x10->SetBinError(5,7376.588);
   p2_avg_et_full_window_9x10->SetBinError(6,4622.277);
   p2_avg_et_full_window_9x10->SetBinError(7,2718.85);
   p2_avg_et_full_window_9x10->SetBinError(8,1466.273);
   p2_avg_et_full_window_9x10->SetBinError(9,727.3243);
   p2_avg_et_full_window_9x10->SetBinError(10,362.2348);
   p2_avg_et_full_window_9x10->SetEntries(1025642);
   p2_avg_et_full_window_9x10->SetStats(0);
   p2_avg_et_full_window_9x10->SetLineWidth(2);
   p2_avg_et_full_window_9x10->SetMarkerStyle(20);
   p2_avg_et_full_window_9x10->SetMarkerSize(1.2);
   p2_avg_et_full_window_9x10->GetXaxis()->SetTitle("Centrality [%]");
   p2_avg_et_full_window_9x10->GetXaxis()->SetNdivisions(505);
   p2_avg_et_full_window_9x10->GetXaxis()->SetLabelFont(42);
   p2_avg_et_full_window_9x10->GetXaxis()->SetLabelSize(0.05);
   p2_avg_et_full_window_9x10->GetXaxis()->SetTitleSize(0.05);
   p2_avg_et_full_window_9x10->GetXaxis()->SetTitleOffset(1.4);
   p2_avg_et_full_window_9x10->GetXaxis()->SetTitleFont(42);
   p2_avg_et_full_window_9x10->GetYaxis()->SetTitle("#bar{#LT E_{T}^{9x10} #GT} [GeV]");
   p2_avg_et_full_window_9x10->GetYaxis()->SetNdivisions(505);
   p2_avg_et_full_window_9x10->GetYaxis()->SetLabelFont(42);
   p2_avg_et_full_window_9x10->GetYaxis()->SetLabelSize(0.05);
   p2_avg_et_full_window_9x10->GetYaxis()->SetTitleSize(0.05);
   p2_avg_et_full_window_9x10->GetYaxis()->SetTitleOffset(1.4);
   p2_avg_et_full_window_9x10->GetYaxis()->SetTitleFont(42);
   p2_avg_et_full_window_9x10->GetZaxis()->SetLabelFont(42);
   p2_avg_et_full_window_9x10->GetZaxis()->SetLabelSize(0.05);
   p2_avg_et_full_window_9x10->GetZaxis()->SetTitleSize(0.05);
   p2_avg_et_full_window_9x10->GetZaxis()->SetTitleOffset(1);
   p2_avg_et_full_window_9x10->GetZaxis()->SetTitleFont(42);
   p2_avg_et_full_window_9x10->Draw("");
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
      tex = new TLatex(0.45,0.75,"9x10 Towers");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
