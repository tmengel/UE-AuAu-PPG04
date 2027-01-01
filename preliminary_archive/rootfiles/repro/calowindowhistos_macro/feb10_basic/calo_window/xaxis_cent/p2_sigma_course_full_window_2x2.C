#ifdef __CLING__
#pragma cling optimize(0)
#endif
void p2_sigma_course_full_window_2x2()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:33:45 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-16,0.06065106,90.66667,1.320107);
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
   
   TProfile *p2_sigma_course_full_window_2x2 = new TProfile("p2_sigma_course_full_window_2x2","p2_sigma_course_full_window_2x2",8, xAxis   p2_sigma_course_full_window_2x2->SetBinEntries(1,98852);
   p2_sigma_course_full_window_2x2->SetBinEntries(2,110450);
   p2_sigma_course_full_window_2x2->SetBinEntries(3,110257);
   p2_sigma_course_full_window_2x2->SetBinEntries(4,110141);
   p2_sigma_course_full_window_2x2->SetBinEntries(5,109952);
   p2_sigma_course_full_window_2x2->SetBinEntries(6,110292);
   p2_sigma_course_full_window_2x2->SetBinEntries(7,110253);
   p2_sigma_course_full_window_2x2->SetBinEntries(8,110649);
   p2_sigma_course_full_window_2x2->SetBinEntries(9,154796);
   p2_sigma_course_full_window_2x2->SetBinContent(1,119498.7);
   p2_sigma_course_full_window_2x2->SetBinContent(2,112424.6);
   p2_sigma_course_full_window_2x2->SetBinContent(3,93113.5);
   p2_sigma_course_full_window_2x2->SetBinContent(4,76257.6);
   p2_sigma_course_full_window_2x2->SetBinContent(5,61423.97);
   p2_sigma_course_full_window_2x2->SetBinContent(6,49184.78);
   p2_sigma_course_full_window_2x2->SetBinContent(7,39388.72);
   p2_sigma_course_full_window_2x2->SetBinContent(8,32683.04);
   p2_sigma_course_full_window_2x2->SetBinContent(9,39291.75);
   p2_sigma_course_full_window_2x2->SetBinError(1,381.1597);
   p2_sigma_course_full_window_2x2->SetBinError(2,339.6153);
   p2_sigma_course_full_window_2x2->SetBinError(3,281.8474);
   p2_sigma_course_full_window_2x2->SetBinError(4,231.2694);
   p2_sigma_course_full_window_2x2->SetBinError(5,186.7275);
   p2_sigma_course_full_window_2x2->SetBinError(6,149.5043);
   p2_sigma_course_full_window_2x2->SetBinError(7,119.7746);
   p2_sigma_course_full_window_2x2->SetBinError(8,99.02955);
   p2_sigma_course_full_window_2x2->SetBinError(9,100.3019);
   p2_sigma_course_full_window_2x2->SetEntries(1025642);
   p2_sigma_course_full_window_2x2->SetStats(0);
   p2_sigma_course_full_window_2x2->SetLineWidth(2);
   p2_sigma_course_full_window_2x2->SetMarkerStyle(20);
   p2_sigma_course_full_window_2x2->SetMarkerSize(1.2);
   p2_sigma_course_full_window_2x2->GetXaxis()->SetTitle("Centrality [%]");
   p2_sigma_course_full_window_2x2->GetXaxis()->SetNdivisions(505);
   p2_sigma_course_full_window_2x2->GetXaxis()->SetLabelFont(42);
   p2_sigma_course_full_window_2x2->GetXaxis()->SetLabelSize(0.05);
   p2_sigma_course_full_window_2x2->GetXaxis()->SetTitleSize(0.05);
   p2_sigma_course_full_window_2x2->GetXaxis()->SetTitleOffset(1.4);
   p2_sigma_course_full_window_2x2->GetXaxis()->SetTitleFont(42);
   p2_sigma_course_full_window_2x2->GetYaxis()->SetTitle("#bar{#sigma}^{2x2} [GeV]");
   p2_sigma_course_full_window_2x2->GetYaxis()->SetNdivisions(505);
   p2_sigma_course_full_window_2x2->GetYaxis()->SetLabelFont(42);
   p2_sigma_course_full_window_2x2->GetYaxis()->SetLabelSize(0.05);
   p2_sigma_course_full_window_2x2->GetYaxis()->SetTitleSize(0.05);
   p2_sigma_course_full_window_2x2->GetYaxis()->SetTitleOffset(1.4);
   p2_sigma_course_full_window_2x2->GetYaxis()->SetTitleFont(42);
   p2_sigma_course_full_window_2x2->GetZaxis()->SetLabelFont(42);
   p2_sigma_course_full_window_2x2->GetZaxis()->SetLabelSize(0.05);
   p2_sigma_course_full_window_2x2->GetZaxis()->SetTitleSize(0.05);
   p2_sigma_course_full_window_2x2->GetZaxis()->SetTitleOffset(1);
   p2_sigma_course_full_window_2x2->GetZaxis()->SetTitleFont(42);
   p2_sigma_course_full_window_2x2->Draw("");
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
