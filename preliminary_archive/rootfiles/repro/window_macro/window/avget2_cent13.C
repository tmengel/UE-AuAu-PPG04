#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avget2_cent13()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:33 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-39.81428,-278288.2,225.6143,1576973);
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
   
   Double_t g_avg_et2_cent13_fx1134[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et2_cent13_fy1134[8] = { 398.3438, 3756.55, 51435.33, 254117.4, 693922.2, 1349282, 2095428, 1232131 };
   Double_t g_avg_et2_cent13_fex1134[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et2_cent13_fey1134[8] = { 0.5586313, 6.182098, 91.46161, 469.5792, 1309.299, 2587.066, 4058.789, 2412.024 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et2_cent13_fx1134,g_avg_et2_cent13_fy1134,g_avg_et2_cent13_fex1134,g_avg_et2_cent13_fey1134);
   gre->SetName("g_avg_et2_cent13");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et2_cent131134 = new TH1F("Graph_g_avg_et2_cent131134","Graph",100,0,185.8);
   Graph_g_avg_et2_cent131134->SetMinimum(1);
   Graph_g_avg_et2_cent131134->SetMaximum(1484210);
   Graph_g_avg_et2_cent131134->SetDirectory(nullptr);
   Graph_g_avg_et2_cent131134->SetStats(0);
   Graph_g_avg_et2_cent131134->SetLineWidth(2);
   Graph_g_avg_et2_cent131134->SetMarkerStyle(20);
   Graph_g_avg_et2_cent131134->SetMarkerSize(1.2);
   Graph_g_avg_et2_cent131134->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et2_cent131134->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent131134->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent131134->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent131134->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent131134->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent131134->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent131134->GetYaxis()->SetTitle("#bar{#LT E_{T}^{2} #GT} [GeV^{2}]");
   Graph_g_avg_et2_cent131134->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent131134->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent131134->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent131134->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent131134->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent131134->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent131134->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent131134->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent131134->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent131134->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et2_cent131134->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et2_cent131134);
   
   gre->Draw("apl");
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
      tex = new TLatex(0.19,0.75,"26-28%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
