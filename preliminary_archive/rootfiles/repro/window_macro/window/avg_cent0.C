#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avg_cent0()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:29 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-37.08211,227.8704,210.132);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetRightMargin(0.15);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   c->SetFrameBorderMode(0);
   
   Double_t g_avg_et_cent0_fx1041[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et_cent0_fy1041[8] = { 0.9241653, 3.65642, 10.9065, 27.13947, 50.49324, 80.96769, 118.7355, 152.1317 };
   Double_t g_avg_et_cent0_fex1041[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et_cent0_fey1041[8] = { 0.000616491, 0.002463012, 0.007414139, 0.01865418, 0.03518078, 0.05725222, 0.08480985, 0.1095781 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et_cent0_fx1041,g_avg_et_cent0_fy1041,g_avg_et_cent0_fex1041,g_avg_et_cent0_fey1041);
   gre->SetName("g_avg_et_cent0");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et_cent01041 = new TH1F("Graph_g_avg_et_cent01041","Graph",100,0,185.8);
   Graph_g_avg_et_cent01041->SetMinimum(0);
   Graph_g_avg_et_cent01041->SetMaximum(197.7712);
   Graph_g_avg_et_cent01041->SetDirectory(nullptr);
   Graph_g_avg_et_cent01041->SetStats(0);
   Graph_g_avg_et_cent01041->SetLineWidth(2);
   Graph_g_avg_et_cent01041->SetMarkerStyle(20);
   Graph_g_avg_et_cent01041->SetMarkerSize(1.2);
   Graph_g_avg_et_cent01041->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et_cent01041->GetXaxis()->SetRange(1,101);
   Graph_g_avg_et_cent01041->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent01041->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent01041->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent01041->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent01041->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent01041->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent01041->GetYaxis()->SetTitle("#bar{#LT E_{T} #GT} [GeV]");
   Graph_g_avg_et_cent01041->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent01041->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent01041->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent01041->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent01041->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent01041->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent01041->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent01041->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent01041->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent01041->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et_cent01041->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et_cent01041);
   
   gre->Draw("ap");
   TLatex *   tex = new TLatex(0.19,0.85,"#it{#bf{sPHENIX}} Preliminary");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.8,"Au+Au#kern[0.05]{#sqrt{s_{NN}} = 200 GeV}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.75,"0-2%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
