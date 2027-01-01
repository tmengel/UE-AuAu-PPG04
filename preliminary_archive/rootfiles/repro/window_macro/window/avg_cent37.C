#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avg_cent37()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:31 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-0.8677678,227.8704,4.917351);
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
   
   Double_t g_avg_et_cent37_fx1078[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et_cent37_fy1078[8] = { 0.02183193, 0.08604592, 0.2560986, 0.6349732, 1.18018, 1.889253, 2.773, 3.560073 };
   Double_t g_avg_et_cent37_fex1078[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et_cent37_fey1078[8] = { 7.044584e-05, 0.0002811157, 0.0008459834, 0.002129321, 0.004001478, 0.006500125, 0.009596484, 0.01242016 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et_cent37_fx1078,g_avg_et_cent37_fy1078,g_avg_et_cent37_fex1078,g_avg_et_cent37_fey1078);
   gre->SetName("g_avg_et_cent37");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et_cent371078 = new TH1F("Graph_g_avg_et_cent371078","Graph",100,0,185.8);
   Graph_g_avg_et_cent371078->SetMinimum(0);
   Graph_g_avg_et_cent371078->SetMaximum(4.628095);
   Graph_g_avg_et_cent371078->SetDirectory(nullptr);
   Graph_g_avg_et_cent371078->SetStats(0);
   Graph_g_avg_et_cent371078->SetLineWidth(2);
   Graph_g_avg_et_cent371078->SetMarkerStyle(20);
   Graph_g_avg_et_cent371078->SetMarkerSize(1.2);
   Graph_g_avg_et_cent371078->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et_cent371078->GetXaxis()->SetRange(1,101);
   Graph_g_avg_et_cent371078->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent371078->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent371078->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent371078->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent371078->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent371078->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent371078->GetYaxis()->SetTitle("#bar{#LT E_{T} #GT} [GeV]");
   Graph_g_avg_et_cent371078->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent371078->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent371078->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent371078->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent371078->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent371078->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent371078->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent371078->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent371078->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent371078->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et_cent371078->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et_cent371078);
   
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
      tex = new TLatex(0.19,0.75,"74-76%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
