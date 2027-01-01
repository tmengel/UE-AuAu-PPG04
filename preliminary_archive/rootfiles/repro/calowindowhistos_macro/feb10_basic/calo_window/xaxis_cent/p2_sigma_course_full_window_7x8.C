#ifdef __CLING__
#pragma cling optimize(0)
#endif
void p2_sigma_course_full_window_7x8()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:33:46 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-16,0.07724526,90.66667,6.027035);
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
   Double_t xAxis[9] = {0, 10, 20, 30, 40, 50, 60, 70, 80}; 
   
   TProfile *p2_sigma_course_full_window_7x8 = new TProfile("p2_sigma_course_full_window_7x8","p2_sigma_course_full_window_7x8",8, xAxis   p2_sigma_course_full_window_7x8->SetBinEntries(1,98852);
   p2_sigma_course_full_window_7x8->SetBinEntries(2,110450);
   p2_sigma_course_full_window_7x8->SetBinEntries(3,110257);
   p2_sigma_course_full_window_7x8->SetBinEntries(4,110141);
   p2_sigma_course_full_window_7x8->SetBinEntries(5,109952);
   p2_sigma_course_full_window_7x8->SetBinEntries(6,110292);
   p2_sigma_course_full_window_7x8->SetBinEntries(7,110253);
   p2_sigma_course_full_window_7x8->SetBinEntries(8,110649);
   p2_sigma_course_full_window_7x8->SetBinEntries(9,154796);
   p2_sigma_course_full_window_7x8->SetBinContent(1,543724.8);
   p2_sigma_course_full_window_7x8->SetBinContent(2,523654.5);
   p2_sigma_course_full_window_7x8->SetBinContent(3,433531);
   p2_sigma_course_full_window_7x8->SetBinContent(4,347749.3);
   p2_sigma_course_full_window_7x8->SetBinContent(5,271217.2);
   p2_sigma_course_full_window_7x8->SetBinContent(6,209859.1);
   p2_sigma_course_full_window_7x8->SetBinContent(7,162742.6);
   p2_sigma_course_full_window_7x8->SetBinContent(8,131256.9);
   p2_sigma_course_full_window_7x8->SetBinContent(9,154068.1);
   p2_sigma_course_full_window_7x8->SetBinError(1,1746.859);
   p2_sigma_course_full_window_7x8->SetBinError(2,1595.612);
   p2_sigma_course_full_window_7x8->SetBinError(3,1325.619);
   p2_sigma_course_full_window_7x8->SetBinError(4,1065.931);
   p2_sigma_course_full_window_7x8->SetBinError(5,833.3344);
   p2_sigma_course_full_window_7x8->SetBinError(6,644.5175);
   p2_sigma_course_full_window_7x8->SetBinError(7,499.7828);
   p2_sigma_course_full_window_7x8->SetBinError(8,401.4216);
   p2_sigma_course_full_window_7x8->SetBinError(9,396.3583);
   p2_sigma_course_full_window_7x8->SetEntries(1025642);
   p2_sigma_course_full_window_7x8->SetStats(0);
   p2_sigma_course_full_window_7x8->SetLineWidth(2);
   p2_sigma_course_full_window_7x8->SetMarkerStyle(20);
   p2_sigma_course_full_window_7x8->SetMarkerSize(1.2);
   p2_sigma_course_full_window_7x8->GetXaxis()->SetTitle("Centrality [%]");
   p2_sigma_course_full_window_7x8->GetXaxis()->SetNdivisions(505);
   p2_sigma_course_full_window_7x8->GetXaxis()->SetLabelFont(42);
   p2_sigma_course_full_window_7x8->GetXaxis()->SetLabelSize(0.05);
   p2_sigma_course_full_window_7x8->GetXaxis()->SetTitleSize(0.05);
   p2_sigma_course_full_window_7x8->GetXaxis()->SetTitleOffset(1.4);
   p2_sigma_course_full_window_7x8->GetXaxis()->SetTitleFont(42);
   p2_sigma_course_full_window_7x8->GetYaxis()->SetTitle("#bar{#sigma}^{7x8} [GeV]");
   p2_sigma_course_full_window_7x8->GetYaxis()->SetNdivisions(505);
   p2_sigma_course_full_window_7x8->GetYaxis()->SetLabelFont(42);
   p2_sigma_course_full_window_7x8->GetYaxis()->SetLabelSize(0.05);
   p2_sigma_course_full_window_7x8->GetYaxis()->SetTitleSize(0.05);
   p2_sigma_course_full_window_7x8->GetYaxis()->SetTitleOffset(1.4);
   p2_sigma_course_full_window_7x8->GetYaxis()->SetTitleFont(42);
   p2_sigma_course_full_window_7x8->GetZaxis()->SetLabelFont(42);
   p2_sigma_course_full_window_7x8->GetZaxis()->SetLabelSize(0.05);
   p2_sigma_course_full_window_7x8->GetZaxis()->SetTitleSize(0.05);
   p2_sigma_course_full_window_7x8->GetZaxis()->SetTitleOffset(1);
   p2_sigma_course_full_window_7x8->GetZaxis()->SetTitleFont(42);
   p2_sigma_course_full_window_7x8->Draw("");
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
