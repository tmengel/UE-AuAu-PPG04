#ifdef __CLING__
#pragma cling optimize(0)
#endif
void p2_sigma_et_full_window_17x17()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:33:47 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-16,-0.0740602,90.66667,11.19419);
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
   
   TProfile *p2_sigma_et_full_window_17x17 = new TProfile("p2_sigma_et_full_window_17x17","p2_sigma_et_full_window_17x17",9, xAxis   p2_sigma_et_full_window_17x17->SetBinEntries(1,43568);
   p2_sigma_et_full_window_17x17->SetBinEntries(2,55283);
   p2_sigma_et_full_window_17x17->SetBinEntries(3,110450);
   p2_sigma_et_full_window_17x17->SetBinEntries(4,110257);
   p2_sigma_et_full_window_17x17->SetBinEntries(5,110141);
   p2_sigma_et_full_window_17x17->SetBinEntries(6,109952);
   p2_sigma_et_full_window_17x17->SetBinEntries(7,110292);
   p2_sigma_et_full_window_17x17->SetBinEntries(8,110253);
   p2_sigma_et_full_window_17x17->SetBinEntries(9,110649);
   p2_sigma_et_full_window_17x17->SetBinEntries(10,154796);
   p2_sigma_et_full_window_17x17->SetBinContent(1,443716.7);
   p2_sigma_et_full_window_17x17->SetBinContent(2,532228.9);
   p2_sigma_et_full_window_17x17->SetBinContent(3,956038.8);
   p2_sigma_et_full_window_17x17->SetBinContent(4,794962.2);
   p2_sigma_et_full_window_17x17->SetBinContent(5,630805.4);
   p2_sigma_et_full_window_17x17->SetBinContent(6,483054);
   p2_sigma_et_full_window_17x17->SetBinContent(7,366807.5);
   p2_sigma_et_full_window_17x17->SetBinContent(8,280408.7);
   p2_sigma_et_full_window_17x17->SetBinContent(9,224322.3);
   p2_sigma_et_full_window_17x17->SetBinContent(10,261245.4);
   p2_sigma_et_full_window_17x17->SetBinError(1,2251.873);
   p2_sigma_et_full_window_17x17->SetBinError(2,2404.951);
   p2_sigma_et_full_window_17x17->SetBinError(3,3068.218);
   p2_sigma_et_full_window_17x17->SetBinError(4,2563.34);
   p2_sigma_et_full_window_17x17->SetBinError(5,2040.43);
   p2_sigma_et_full_window_17x17->SetBinError(6,1564.763);
   p2_sigma_et_full_window_17x17->SetBinError(7,1186.785);
   p2_sigma_et_full_window_17x17->SetBinError(8,907.1189);
   p2_sigma_et_full_window_17x17->SetBinError(9,721.9311);
   p2_sigma_et_full_window_17x17->SetBinError(10,707.3812);
   p2_sigma_et_full_window_17x17->SetEntries(1025641);
   p2_sigma_et_full_window_17x17->SetStats(0);
   p2_sigma_et_full_window_17x17->SetLineWidth(2);
   p2_sigma_et_full_window_17x17->SetMarkerStyle(20);
   p2_sigma_et_full_window_17x17->SetMarkerSize(1.2);
   p2_sigma_et_full_window_17x17->GetXaxis()->SetTitle("Centrality [%]");
   p2_sigma_et_full_window_17x17->GetXaxis()->SetNdivisions(505);
   p2_sigma_et_full_window_17x17->GetXaxis()->SetLabelFont(42);
   p2_sigma_et_full_window_17x17->GetXaxis()->SetLabelSize(0.05);
   p2_sigma_et_full_window_17x17->GetXaxis()->SetTitleSize(0.05);
   p2_sigma_et_full_window_17x17->GetXaxis()->SetTitleOffset(1.4);
   p2_sigma_et_full_window_17x17->GetXaxis()->SetTitleFont(42);
   p2_sigma_et_full_window_17x17->GetYaxis()->SetTitle("#bar{#sigma}^{17x17} [GeV]");
   p2_sigma_et_full_window_17x17->GetYaxis()->SetNdivisions(505);
   p2_sigma_et_full_window_17x17->GetYaxis()->SetLabelFont(42);
   p2_sigma_et_full_window_17x17->GetYaxis()->SetLabelSize(0.05);
   p2_sigma_et_full_window_17x17->GetYaxis()->SetTitleSize(0.05);
   p2_sigma_et_full_window_17x17->GetYaxis()->SetTitleOffset(1.4);
   p2_sigma_et_full_window_17x17->GetYaxis()->SetTitleFont(42);
   p2_sigma_et_full_window_17x17->GetZaxis()->SetLabelFont(42);
   p2_sigma_et_full_window_17x17->GetZaxis()->SetLabelSize(0.05);
   p2_sigma_et_full_window_17x17->GetZaxis()->SetTitleSize(0.05);
   p2_sigma_et_full_window_17x17->GetZaxis()->SetTitleOffset(1);
   p2_sigma_et_full_window_17x17->GetZaxis()->SetTitleFont(42);
   p2_sigma_et_full_window_17x17->Draw("");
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
      tex = new TLatex(0.45,0.75,"17x17 Towers");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
